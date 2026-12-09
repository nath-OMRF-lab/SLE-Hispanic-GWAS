#!/usr/bin/env python
"""
scripts/run_gwas.py

Stage 8: GWAS association test. Two mutually exclusive modes:

  --bfile + --plink   Runs PLINK1.9's --logistic (case/control) or --linear
                       (quantitative) regression of phenotype on hard-call
                       genotype across the final QC'd bfile.

  --pfile + --plink2   Runs PLINK2's --glm dosage-aware regression directly
                       against a PLINK2 fileset (.pgen/.pvar/.psam). PLINK2
                       reads the DS (dosage) field from the pgen automatically
                       when present, so this is the dosage/imputed-data path;
                       --keep supplies the unrelated-sample list (the pgen
                       carries the full un-QC'd sample set, unlike --bfile
                       which is already restricted). Phenotype is read
                       straight from the .psam (PHENO1 column).

Both modes adjust for the same selected-PC covariate file as covariates.
--hide-covar keeps the output to one row per SNP (the ADD term) instead of
also emitting a row per covariate. For a binary phenotype, both engines are
told to report the regression coefficient (log-odds) instead of the odds
ratio, so downstream files carry BETA/SE directly -- PLINK1.9 via the bare
"beta" modifier, PLINK2 (which dropped that modifier) via "cols=+beta,
-orbeta" swapping its default OR column set for the coefficient one.

Examples:
    python scripts/run_gwas.py \
        --bfile results/qc_final/LAMR_3pc \
        --covar results/pca/LAMR_3pc.covariates.txt \
        --model logistic --ci 0.95 \
        --plink plink.exe \
        --out results/gwas/LAMR_3pc

    python scripts/run_gwas.py \
        --pfile input/Yuc_topmed_imputed/Yuc_topmed.final \
        --keep results/relatedness/Yuc_topmed_imputed_3pc.fam \
        --covar results/pca/Yuc_topmed_imputed_3pc.covariates.txt \
        --model logistic --ci 0.95 \
        --plink2 plink2.exe \
        --out results/gwas/Yuc_topmed_imputed_3pc
"""
import argparse
import glob
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_bim_lines, run_plink, run_plink2  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", help="Final QC'd, unrelated-sample PLINK1.9 bfile prefix (bed/bim/fam mode)")
    p.add_argument("--plink", help="Path to plink (1.9) executable (bed/bim/fam mode)")
    p.add_argument("--pfile", help="Dosage PLINK2 fileset prefix (pgen/pvar/psam mode)")
    p.add_argument("--plink2", help="Path to plink2 executable (pgen/pvar/psam mode)")
    p.add_argument("--keep", help="Unrelated-sample keep-list .fam (pgen/pvar/psam mode)")
    p.add_argument("--covar", required=True, help="PLINK covariate file (FID IID PC1..PCK, no header)")
    p.add_argument("--model", required=True, choices=["logistic", "linear"], help="Regression model")
    p.add_argument("--ci", type=float, required=True, help="Confidence interval width, e.g. 0.95")
    p.add_argument(
        "--maf", type=float, default=None,
        help="Minimum minor allele frequency for a variant to be tested (analysis.yaml snp_qc.maf). "
             "Only meaningful for --pfile mode: --bfile mode's input already passed through Stage 1 "
             "qc_snps with this same threshold, so the hard-call path doesn't need it applied again here.",
    )
    p.add_argument("--out", required=True, help="Output prefix; writes <out>.assoc.<model>")
    args = p.parse_args()

    if bool(args.bfile) == bool(args.pfile):
        p.error("exactly one of --bfile or --pfile is required")
    if args.bfile and not args.plink:
        p.error("--plink is required with --bfile")
    if args.pfile and not (args.plink2 and args.keep):
        p.error("--plink2 and --keep are required with --pfile")
    return args


def _detect_id_convention(psam_path, keep_fam_path):
    """A pfile's own sample IDs (its .psam IID column) can follow either of
    two conventions depending on how it was built: plain IID (true
    IID-only pgens), or "FID_IID" (plink2's DEFAULT --export vcf
    sample-column convention, preserved verbatim through a TOPMed
    round-trip and re-imported without --id-delim, so the pgen's own "IID"
    is really the original FID+"_"+IID pasted together -- confirmed
    empirically on the Yuc chr16 imputed dataset, whose original FID/IID
    scheme (FID="YUC", IID="<number>_<code>"-style) itself contains underscores, so
    plink2 --id-delim can't reliably split it back apart on import:
    "Error: More than two instances of '_' in sample ID."). Detected here
    by checking, for the first FID/IID pair in the original keep-list
    .fam, whether the merged "FID_IID" form is present in the psam's own
    IID set; used to build correctly-matching --keep and --covar files
    without guessing. Returns True if "FID_IID" is the pfile's convention,
    False if plain IID is."""
    psam_iids = set()
    with open(psam_path) as fh:
        for line in fh:
            if line.startswith("#") and not line.startswith("#IID"):
                continue
            token = line.strip().split()[0]
            if token == "#IID":
                continue
            psam_iids.add(token)
    with open(keep_fam_path) as fh:
        fid, iid = fh.readline().split()[:2]
    return f"{fid}_{iid}" in psam_iids


def _covar_iid_file(covar_path, out_prefix, use_merged_id):
    """Drop the FID column (or merge it into the IID per use_merged_id) and
    add the header PLINK2 requires; return (path, n_covars)."""
    covar_iid_path = f"{out_prefix}.covar_iid.txt"
    with open(covar_path) as fh, open(covar_iid_path, "w") as out:
        n_covars = None
        for line in fh:
            fields = line.strip().split()
            if n_covars is None:
                n_covars = len(fields) - 2
                out.write(" ".join(["#IID"] + [f"PC{i}" for i in range(1, n_covars + 1)]) + "\n")
            iid = f"{fields[0]}_{fields[1]}" if use_merged_id else fields[1]
            out.write(" ".join([iid] + fields[2:]) + "\n")
    return covar_iid_path, n_covars


def _keep_iid_file(keep_fam_path, out_prefix, use_merged_id):
    """Reduce a FID+IID .fam keep-list to the ID format the pfile's IID-only
    sample space needs (see _detect_id_convention for why there are two
    possible conventions)."""
    keep_iid_path = f"{out_prefix}.keep_iid.txt"
    with open(keep_fam_path) as fh, open(keep_iid_path, "w") as out:
        for line in fh:
            fid, iid = line.split()[:2]
            out.write((f"{fid}_{iid}" if use_merged_id else iid) + "\n")
    return keep_iid_path


def _run_bfile(args, test_modifiers):
    with open(args.covar) as fh:
        n_covars = len(fh.readline().strip().split()) - 2
    n_variants = count_bim_lines(args.bfile + ".bim")
    logger.info("GWAS: %d variants, model=%s, %d PC covariates (plink1.9/bed)", n_variants, args.model, n_covars)

    plink_args = [
        "--bfile", args.bfile,
        f"--{args.model}", *test_modifiers,
        "--ci", str(args.ci),
        "--covar", args.covar,
        "--covar-number", f"1-{n_covars}",
    ]
    run_plink(args.plink, plink_args, args.out)


def _run_pfile(args, test_modifiers):
    use_merged_id = _detect_id_convention(args.pfile + ".psam", args.keep)
    logger.info("GWAS: pfile sample ID convention = %s", "FID_IID merged" if use_merged_id else "plain IID")
    covar_iid_path, n_covars = _covar_iid_file(args.covar, args.out, use_merged_id)
    keep_iid_path = _keep_iid_file(args.keep, args.out, use_merged_id)
    logger.info(
        "GWAS: model=%s, %d PC covariates, maf=%s (plink2/pgen dosage, pfile=%s)",
        args.model, n_covars, args.maf, args.pfile
    )

    plink_args = [
        "--pfile", args.pfile,
        "--keep", keep_iid_path,
        "--glm", *test_modifiers,
        "--ci", str(args.ci),
        "--covar", covar_iid_path,
        "--covar-name", f"PC1-PC{n_covars}",
    ]
    if args.maf is not None:
        # Applied here, not upstream: the pfile mode reads the raw imputed
        # pgen directly (no qc_snps stage in this path -- see module
        # docstring), so this is the only place a dosage-path GWAS ever
        # gets a MAF floor. --geno/--hwe are deliberately NOT added here;
        # see data.yaml's per-dataset rationale for why those two don't
        # apply to dosage data the way they do to hard calls.
        plink_args += ["--maf", str(args.maf)]
    run_plink2(args.plink2, plink_args, args.out)

    # PLINK2 names its output "<out>.<phenotype>.glm.<model-variant>" (e.g.
    # ".PHENO1.glm.logistic.hybrid" with firth fallback, or ".PHENO1.glm.linear")
    # rather than "<out>.assoc.<model>"; normalize so downstream stages don't
    # need to know which engine produced the result.
    matches = glob.glob(f"{args.out}.*.glm.*")
    if len(matches) != 1:
        raise RuntimeError(
            f"GWAS: expected exactly one plink2 --glm output file matching {args.out}.*.glm.*, found {matches}"
        )
    os.replace(matches[0], f"{args.out}.assoc.{args.model}")


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    if args.bfile:
        # PLINK1.9's bare "beta" modifier reports the regression coefficient
        # instead of the odds ratio.
        test_modifiers = ["hide-covar", "beta"] if args.model == "logistic" else ["hide-covar"]
        _run_bfile(args, test_modifiers)
    else:
        # PLINK2 dropped the bare "beta" modifier; the equivalent is
        # swapping the default "orbeta" (OR for case/control) column set for
        # "beta" (the coefficient) via cols=.
        test_modifiers = ["hide-covar", "cols=+beta,-orbeta"] if args.model == "logistic" else ["hide-covar"]
        _run_pfile(args, test_modifiers)

    result_path = f"{args.out}.assoc.{args.model}"
    logger.info("GWAS: wrote %s", result_path)


if __name__ == "__main__":
    main()
