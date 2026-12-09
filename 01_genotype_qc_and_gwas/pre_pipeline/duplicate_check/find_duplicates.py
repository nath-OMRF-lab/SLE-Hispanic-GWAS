#!/usr/bin/env python
"""
scripts/find_duplicates.py -- deduplicate pipeline

Cross-cohort genetic duplicate/MZ-twin detection across an arbitrary number
of PLINK1.9 filesets (LAMR, CLM, MEX, MEX123, YUC by default), run on the
HPC cluster. Same core method as gwassnakemake/utilities/check_multi_cohort_duplicates.py
(KING-robust kinship on a common, LD-pruned, allele-matched SNP panel merged
across all cohorts), but reworked output: a simple cohort x cohort
duplication MATRIX (within- and between-dataset counts) instead of a long
pair list, split by case/control concordance, plus a summary sheet.

Method:
  1. Find autosomal SNP positions common to ALL cohorts, same pair of
     alleles (order-insensitive) at each position.
  2. Extract those positions per cohort, rename to a shared chr:pos ID
     scheme (so merging works regardless of each cohort's own rsID/naming).
  3. Merge all cohorts into one fileset (plink1.9 --bmerge, folded pairwise).
  4. LD-prune the merge (50kb window, step 5, r2<0.2 -- standard default).
  5. KING-robust kinship for every pair in the combined set (plink2
     --make-king-table).
  6. Duplicate/MZ-twin pairs: kinship > 0.354 (Manichaikul et al. 2010).
  7. Build the Excel report:
       - Duplication_Matrix: cohort x cohort grid, ALL duplicate pairs
         (within-cohort counts on the diagonal, between-cohort off it)
       - Case_Duplicates: same grid, only pairs where BOTH sides are cases
       - Control_Duplicates: same grid, only pairs where BOTH sides are
         controls
       - Summary: per-cohort N, total duplicate pairs, case/control/
         discordant breakdown, run parameters
       - Duplicate_Pairs_Detail: every individual pair (FID/IID/cohort/
         phenotype on each side) for traceability

Standalone script, no external project dependencies (self-contained).

Example:
    python scripts/find_duplicates.py \\
        --cohort LAMR=LAMR/raw_37/raw \\
        --cohort CLM=CLM/raw_37/raw \\
        --cohort MEX=MEX/raw_37/raw \\
        --cohort MEX123=MEX123/raw_37/raw \\
        --cohort YUC=YUC/raw_37/raw \\
        --plink plink --plink2 plink2 \\
        --work-dir results/work \\
        --out-xlsx results/duplication_report.xlsx
"""
from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys

import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

FAM_COLS = ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"]
BIM_COLS = ["CHROM", "ID", "CM", "POS", "A1", "A2"]
PHENOTYPE_LABELS = {"1": "Control", "2": "Case"}
DUPLICATE_KINSHIP_CUTOFF = 0.354  # Manichaikul et al. 2010, duplicate/MZ-twin


def run(cmd, out_prefix):
    full_cmd = cmd + ["--out", out_prefix]
    logger.info("Running: %s", " ".join(full_cmd))
    result = subprocess.run(full_cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed (exit {result.returncode}): {' '.join(full_cmd)}\n"
            f"{result.stdout}\n{result.stderr}"
        )
    return result


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument(
        "--cohort", action="append", required=True, metavar="LABEL=BFILE_PREFIX",
        help="One cohort to include; repeat for each. Needs >= 2.",
    )
    p.add_argument("--plink", required=True, help="Path to plink (1.9) executable")
    p.add_argument("--plink2", required=True, help="Path to plink2 executable")
    p.add_argument("--window-kb", type=int, default=50)
    p.add_argument("--step", type=int, default=5)
    p.add_argument("--r2", type=float, default=0.2)
    p.add_argument("--min-kinship", type=float, default=0.0884, help="2nd-degree cutoff; floor for the kinship table")
    p.add_argument("--work-dir", required=True)
    p.add_argument("--out-xlsx", required=True)
    args = p.parse_args()

    cohorts = {}
    for spec in args.cohort:
        if "=" not in spec:
            p.error(f"--cohort must be LABEL=BFILE_PREFIX, got: {spec}")
        label, bfile = spec.split("=", 1)
        cohorts[label] = bfile
    if len(cohorts) < 2:
        p.error("need at least 2 --cohort entries")
    args.cohorts = cohorts
    return args


def read_fam(bfile, label):
    df = pd.read_csv(bfile + ".fam", sep=r"\s+", header=None, names=FAM_COLS, dtype=str)
    df["cohort"] = label
    return df


def read_bim(bfile):
    return pd.read_csv(bfile + ".bim", sep=r"\s+", header=None, names=BIM_COLS, dtype={"CHROM": str, "POS": int})


def common_variant_ids(bims):
    autosomes = {str(c) for c in range(1, 23)}
    labels = list(bims)
    frames = {}
    for label, bim in bims.items():
        b = bim[bim["CHROM"].isin(autosomes)].drop_duplicates(subset=["CHROM", "POS"], keep=False)
        frames[label] = b.rename(
            columns={"ID": f"ID__{label}", "A1": f"A1__{label}", "A2": f"A2__{label}"}
        )[["CHROM", "POS", f"ID__{label}", f"A1__{label}", f"A2__{label}"]]

    merged = frames[labels[0]]
    for label in labels[1:]:
        merged = merged.merge(frames[label], on=["CHROM", "POS"])

    def _canonical(label):
        a1, a2 = merged[f"A1__{label}"], merged[f"A2__{label}"]
        lo = a1.where(a1 <= a2, a2)
        hi = a2.where(a1 <= a2, a1)
        return lo + ":" + hi

    ref = _canonical(labels[0])
    allele_match = pd.Series(True, index=merged.index)
    for label in labels[1:]:
        allele_match &= _canonical(label) == ref
    merged = merged[allele_match]

    logger.info("Common autosomal, allele-matched variant positions across all %d cohorts: %d", len(labels), len(merged))
    return {label: merged[f"ID__{label}"].tolist() for label in labels}


def prep_for_merge(plink2_path, bfile, variant_ids, work_dir, tag):
    os.makedirs(work_dir, exist_ok=True)
    out_prefix = os.path.join(work_dir, f"{tag}_common")
    if os.path.exists(out_prefix + ".bed"):
        logger.info("Reusing existing %s (delete it to force a rerun)", out_prefix + ".bed")
        return out_prefix
    extract_path = os.path.join(work_dir, f"{tag}.extract.txt")
    with open(extract_path, "w", newline="\n") as fh:
        fh.write("\n".join(variant_ids))

    subset_prefix = os.path.join(work_dir, f"{tag}_subset")
    run([plink2_path, "--bfile", bfile, "--extract", extract_path, "--make-bed", "--memory", "8000"], subset_prefix)

    run(
        [plink2_path, "--bfile", subset_prefix, "--set-all-var-ids", "@:#",
         "--new-id-max-allele-len", "100", "--make-bed", "--memory", "8000"],
        out_prefix,
    )
    return out_prefix


def merge_pair(plink_path, prefix_a, prefix_b, merge_out):
    if os.path.exists(merge_out + ".bed"):
        logger.info("Reusing existing %s (delete it to force a rerun)", merge_out + ".bed")
        return merge_out
    try:
        run(
            [plink_path, "--bfile", prefix_a, "--bmerge", f"{prefix_b}.bed", f"{prefix_b}.bim", f"{prefix_b}.fam",
             "--make-bed", "--allow-no-sex"],
            merge_out,
        )
    except RuntimeError:
        missnp = merge_out + "-merge.missnp"
        if not os.path.exists(missnp):
            raise
        logger.info("Merge conflict on %s variants; excluding and retrying once", sum(1 for _ in open(missnp)))
        prefix_a_clean = prefix_a + "_clean"
        run([plink_path, "--bfile", prefix_a, "--exclude", missnp, "--make-bed"], prefix_a_clean)
        run(
            [plink_path, "--bfile", prefix_a_clean, "--bmerge", f"{prefix_b}.bed", f"{prefix_b}.bim", f"{prefix_b}.fam",
             "--make-bed", "--allow-no-sex"],
            merge_out,
        )
    return merge_out


def merge_all(plink_path, prefixes, work_dir):
    labels = list(prefixes)
    current = prefixes[labels[0]]
    for label in labels[1:]:
        current = merge_pair(plink_path, current, prefixes[label], os.path.join(work_dir, f"merged_thru_{label}"))
    return current


def prune(plink_path, bfile, window_kb, step, r2, work_dir):
    out_prefix = os.path.join(work_dir, "merged_final")
    if os.path.exists(out_prefix + ".prune.in"):
        logger.info("Reusing existing %s (delete it to force a rerun)", out_prefix + ".prune.in")
        return out_prefix + ".prune.in"
    run([plink_path, "--bfile", bfile, "--indep-pairwise", f"{window_kb}kb", str(step), str(r2), "--allow-no-sex"], out_prefix)
    return out_prefix + ".prune.in"


def king_table(plink2_path, bfile, extract, min_kinship, work_dir):
    out_prefix = os.path.join(work_dir, "merged_king")
    if not os.path.exists(out_prefix + ".kin0"):
        run(
            [plink2_path, "--bfile", bfile, "--extract", extract, "--make-king-table",
             "cols=fid,id,nsnp,kinship", "--king-table-filter", str(min_kinship), "--memory", "16000"],
            out_prefix,
        )
    else:
        logger.info("Reusing existing %s (delete it to force a rerun)", out_prefix + ".kin0")
    kin0 = pd.read_csv(out_prefix + ".kin0", sep="\t")
    kin0.columns = [c.lstrip("#") for c in kin0.columns]
    return kin0


def build_pairs(kin0, id_to_cohort, id_to_phenotype):
    kin0 = kin0.copy()
    kin0["cohort_1"] = list(zip(kin0["FID1"], kin0["IID1"]))
    kin0["cohort_2"] = list(zip(kin0["FID2"], kin0["IID2"]))
    kin0["phenotype_1"] = kin0["cohort_1"].map(id_to_phenotype)
    kin0["phenotype_2"] = kin0["cohort_2"].map(id_to_phenotype)
    kin0["FID_1"] = kin0["FID1"]
    kin0["IID_1"] = kin0["IID1"]
    kin0["FID_2"] = kin0["FID2"]
    kin0["IID_2"] = kin0["IID2"]
    kin0["cohort_1"] = kin0["cohort_1"].map(id_to_cohort)
    kin0["cohort_2"] = kin0["cohort_2"].map(id_to_cohort)
    kin0["status_1"] = kin0["phenotype_1"].map(PHENOTYPE_LABELS).fillna("Unknown/missing")
    kin0["status_2"] = kin0["phenotype_2"].map(PHENOTYPE_LABELS).fillna("Unknown/missing")
    kin0["is_duplicate"] = kin0["KINSHIP"] > DUPLICATE_KINSHIP_CUTOFF
    return kin0.sort_values("KINSHIP", ascending=False).reset_index(drop=True)


def duplication_matrix(dup_pairs, labels, status_filter=None):
    """N x N DataFrame: cell[i][j] = count of duplicate pairs between cohort i
    and cohort j (symmetric off-diagonal), cell[i][i] = within-cohort dup
    pairs. status_filter, if given, restricts to pairs where BOTH sides have
    that status (e.g. "Case" or "Control")."""
    mat = pd.DataFrame(0, index=labels, columns=labels, dtype=int)
    d = dup_pairs[dup_pairs["is_duplicate"]]
    if status_filter is not None:
        d = d[(d["status_1"] == status_filter) & (d["status_2"] == status_filter)]
    for _, r in d.iterrows():
        c1, c2 = r["cohort_1"], r["cohort_2"]
        mat.loc[c1, c2] += 1
        if c1 != c2:
            mat.loc[c2, c1] += 1
        else:
            # within-cohort pair counted once on the diagonal, not doubled
            mat.loc[c1, c1] -= 1
    return mat


def build_summary(fams, dup_pairs, min_kinship, n_common_snps, labels):
    d = dup_pairs[dup_pairs["is_duplicate"]]
    n_total = len(d)
    n_case_case = int(((d["status_1"] == "Case") & (d["status_2"] == "Case")).sum())
    n_control_control = int(((d["status_1"] == "Control") & (d["status_2"] == "Control")).sum())
    n_discordant = int((d["status_1"] != d["status_2"]).sum())
    n_within = int((d["cohort_1"] == d["cohort_2"]).sum())
    n_between = n_total - n_within

    rows = [(f"{label} samples", len(fams[label])) for label in labels]
    rows += [
        ("Common allele-matched autosomal SNP positions used", n_common_snps),
        (f"Genetic pairs reported (kinship > {min_kinship})", len(dup_pairs)),
        (f"Duplicate/MZ-twin pairs (kinship > {DUPLICATE_KINSHIP_CUTOFF}), TOTAL", n_total),
        ("  .. within a single dataset", n_within),
        ("  .. between two different datasets", n_between),
        ("  .. both sides Case", n_case_case),
        ("  .. both sides Control", n_control_control),
        ("  .. Case/Control status DISAGREES between the two sides", n_discordant),
    ]
    return pd.DataFrame(rows, columns=["metric", "value"])


def write_report(out_xlsx, fams, dup_pairs, min_kinship, n_common_snps, labels):
    os.makedirs(os.path.dirname(out_xlsx) or ".", exist_ok=True)

    all_matrix = duplication_matrix(dup_pairs, labels)
    case_matrix = duplication_matrix(dup_pairs, labels, status_filter="Case")
    control_matrix = duplication_matrix(dup_pairs, labels, status_filter="Control")
    summary = build_summary(fams, dup_pairs, min_kinship, n_common_snps, labels)
    detail = dup_pairs[dup_pairs["is_duplicate"]][
        ["cohort_1", "FID_1", "IID_1", "status_1", "cohort_2", "FID_2", "IID_2", "status_2", "KINSHIP"]
    ].reset_index(drop=True)

    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="Summary", index=False)
        all_matrix.to_excel(writer, sheet_name="Duplication_Matrix")
        case_matrix.to_excel(writer, sheet_name="Case_Duplicates")
        control_matrix.to_excel(writer, sheet_name="Control_Duplicates")
        detail.to_excel(writer, sheet_name="Duplicate_Pairs_Detail", index=False)
    logger.info("Wrote report: %s", out_xlsx)


def main():
    args = parse_args()
    args.plink = os.path.abspath(args.plink) if os.sep in args.plink or "/" in args.plink else args.plink
    args.plink2 = os.path.abspath(args.plink2) if os.sep in args.plink2 or "/" in args.plink2 else args.plink2
    args.cohorts = {label: os.path.abspath(bfile) for label, bfile in args.cohorts.items()}
    args.work_dir = os.path.abspath(args.work_dir)
    args.out_xlsx = os.path.abspath(args.out_xlsx)
    os.makedirs(args.work_dir, exist_ok=True)

    labels = list(args.cohorts)
    fams = {label: read_fam(bfile, label) for label, bfile in args.cohorts.items()}

    bims = {label: read_bim(bfile) for label, bfile in args.cohorts.items()}
    ids_by_cohort = common_variant_ids(bims)
    n_common_snps = len(next(iter(ids_by_cohort.values())))

    prefixes = {
        label: prep_for_merge(args.plink2, args.cohorts[label], ids_by_cohort[label], args.work_dir, label)
        for label in labels
    }
    merged_prefix = merge_all(args.plink, prefixes, args.work_dir)

    prune_in = prune(args.plink, merged_prefix, args.window_kb, args.step, args.r2, args.work_dir)
    kin0 = king_table(args.plink2, merged_prefix, prune_in, args.min_kinship, args.work_dir)

    all_fam = pd.concat(fams.values(), ignore_index=True)
    id_to_cohort = {(r.FID, r.IID): r.cohort for r in all_fam.itertuples()}
    id_to_phenotype = {(r.FID, r.IID): r.PHENOTYPE for r in all_fam.itertuples()}
    dup_pairs = build_pairs(kin0, id_to_cohort, id_to_phenotype)

    write_report(args.out_xlsx, fams, dup_pairs, args.min_kinship, n_common_snps, labels)


if __name__ == "__main__":
    main()
