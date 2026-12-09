#!/usr/bin/env python
"""
scripts/freq_case_control_pfile.py

Stage 8d(i) for pfile (dosage/imputed) datasets: case/control effect-allele
frequency computed straight from the dosage pgen, not the hard-call bfile.

Why this exists: plain `plink --freq case-control` on qc_final's hard-call
bfile only covers whatever was directly genotyped on the original array --
for an imputed dataset, most tested (and most *significant*) variants were
never on that array at all (they're TOPMed-imputed, chr:pos-named, not in
the array's rsID space), so build_sig_hits_freq.py's join against that file
silently produced empty frequency columns for exactly the variants the
report table exists to show (found 2026-09-03 on Yuc_chr16_imputed's
significant-hits table). Runs plink2 --freq twice (once per phenotype
value, via --keep-if) directly against the dosage pfile instead, then
merges into the same CHR/SNP/A1/A2/MAF_A/MAF_U/NCHROBS_A/NCHROBS_U column
layout plink 1.9's --freq case-control writes, so build_sig_hits_freq.py
needs no changes -- this is a drop-in replacement input file for pfile-mode
datasets.

Note: plink2's dosage-aware --freq reports allele frequency by expectation
over dosages (not hard-call counts), and NCHROBS here is 2 * (non-missing
sample count) as plink2's own --freq reports it -- consistent in spirit
with plink 1.9's NCHROBS, not required to be bit-identical.

Example:
    python scripts/freq_case_control_pfile.py \
        --pfile input/Yuc_topmed_imputed/Yuc_topmed.final \
        --keep results/relatedness/Yuc_topmed_imputed_3pc.fam \
        --plink2 OLD/plink2.exe \
        --out-prefix results/gwas/Yuc_topmed_imputed_3pc.freq \
        --out-frq-cc results/gwas/Yuc_topmed_imputed_3pc.freq.frq.cc
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import run_plink2  # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pfile", required=True, help="Dosage PLINK2 fileset prefix (.pgen/.pvar/.psam)")
    p.add_argument("--keep", required=True, help="Unrelated-sample keep-list .fam (same one run_gwas.py uses)")
    p.add_argument("--plink2", required=True, help="Path to plink2 executable")
    p.add_argument("--out-prefix", required=True, help="Prefix for intermediate plink2 outputs")
    p.add_argument("--out-frq-cc", required=True, help="Final merged .frq.cc-compatible output path")
    return p.parse_args()


def _keep_iid_file(keep_fam_path, psam_path, out_prefix):
    """Same dual-convention handling as run_gwas.py's _keep_iid_file / _detect_id_convention
    (see that module for the full rationale) -- writes both plain-IID and
    FID_IID candidate spellings so whichever convention this pfile's own
    IDs use is matched."""
    keep_iid_path = f"{out_prefix}.keep_iid.txt"
    with open(keep_fam_path) as fh, open(keep_iid_path, "w") as out:
        for line in fh:
            fid, iid = line.split()[:2]
            out.write(iid + "\n")
            if fid != iid:
                out.write(f"{fid}_{iid}\n")
    return keep_iid_path


def _run_freq(plink2, pfile, keep_iid_path, pheno_value, out_prefix):
    plink_args = [
        "--pfile", pfile,
        "--keep", keep_iid_path,
        "--keep-if", f"PHENO1=={pheno_value}",
        "--freq",
    ]
    run_plink2(plink2, plink_args, out_prefix)
    return f"{out_prefix}.afreq"


def _load_afreq(path):
    """plink2 --freq output: #CHROM ID REF ALT ALT_FREQS OBS_CT (tab-sep)."""
    freq = {}
    with open(path) as fh:
        header = fh.readline().strip().split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            snp = fields[idx["ID"]]
            freq[snp] = {
                "CHR": fields[idx["#CHROM"]],
                "A1": fields[idx["ALT"]],
                "A2": fields[idx["REF"]],
                "MAF": fields[idx["ALT_FREQS"]],
                "OBS_CT": fields[idx["OBS_CT"]],
            }
    return freq


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out_prefix), exist_ok=True)

    keep_iid_path = _keep_iid_file(args.keep, args.pfile + ".psam", args.out_prefix)

    case_afreq = _run_freq(args.plink2, args.pfile, keep_iid_path, 2, f"{args.out_prefix}.cases")
    ctrl_afreq = _run_freq(args.plink2, args.pfile, keep_iid_path, 1, f"{args.out_prefix}.controls")

    cases = _load_afreq(case_afreq)
    ctrls = _load_afreq(ctrl_afreq)

    written = 0
    with open(args.out_frq_cc, "w") as out:
        out.write(" CHR\tSNP\tA1\tA2\tMAF_A\tMAF_U\tNCHROBS_A\tNCHROBS_U\n")
        for snp, c in cases.items():
            u = ctrls.get(snp)
            if u is None:
                continue
            # ALT (A1) allele must match between the two runs to report the
            # same allele's frequency in both columns; plink2's ALT choice
            # from a pgen is deterministic per-site regardless of --keep-if,
            # so this should always hold -- skip (don't silently misreport)
            # on the rare occasion it doesn't.
            if c["A1"] != u["A1"] or c["A2"] != u["A2"]:
                continue
            out.write(f"{c['CHR']}\t{snp}\t{c['A1']}\t{c['A2']}\t{c['MAF']}\t{u['MAF']}\t{c['OBS_CT']}\t{u['OBS_CT']}\n")
            written += 1

    print(f"freq_case_control_pfile: wrote {written} variants -> {args.out_frq_cc}", file=sys.stderr)


if __name__ == "__main__":
    main()
