#!/usr/bin/env python
"""
scripts/qc_snps.py

Stage 1: SNP-level QC. Filters a raw PLINK1.9 binary fileset down to
variants passing missingness, minor-allele-frequency, and Hardy-Weinberg
equilibrium thresholds, optionally restricted to autosomes (chr 1-22).
PLINK1.9 automatically excludes cases from the HWE test for case/control
phenotypes, so cases departing HWE due to real disease association aren't
penalized.

Example:
    python scripts/qc_snps.py \
        --bfile input/LAMR_3pc \
        --geno 0.05 --maf 0.01 --hwe 1e-6 --autosomal-only \
        --plink plink.exe \
        --out results/qc_snps/LAMR_3pc \
        --summary-json results/qc_snps/LAMR_3pc.summary.json
"""
import argparse
import json
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_bim_lines, parse_plink_log, run_plink  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="Input PLINK bfile prefix")
    p.add_argument(
        "--geno", type=float, default=None,
        help="Max per-SNP missingness; omit to skip this filter (e.g. on imputed data)",
    )
    p.add_argument("--maf", type=float, required=True, help="Min minor allele frequency")
    p.add_argument(
        "--hwe", type=float, default=None,
        help="HWE exact test p-value threshold; omit to skip this filter (e.g. on imputed data)",
    )
    p.add_argument("--autosomal-only", action="store_true", help="Restrict to chromosomes 1-22")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--out", required=True, help="Output PLINK bfile prefix")
    p.add_argument("--summary-json", required=True, help="Where to write the QC summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_in = count_bim_lines(args.bfile + ".bim")
    logger.info("SNP QC: %d variants in %s", n_in, args.bfile)

    plink_args = ["--bfile", args.bfile]
    if args.autosomal_only:
        plink_args += ["--chr", "1-22"]
    if args.geno is not None:
        plink_args += ["--geno", str(args.geno)]
    plink_args += ["--maf", str(args.maf)]
    if args.hwe is not None:
        plink_args += ["--hwe", str(args.hwe)]
    plink_args += ["--make-bed"]

    log_text = run_plink(args.plink, plink_args, args.out)
    counts = parse_plink_log(log_text)
    n_out = count_bim_lines(args.out + ".bim")

    removed_missing = counts.get("variants_removed_missing", 0)
    removed_hwe = counts.get("variants_removed_hwe", 0)
    removed_maf = counts.get("variants_removed_maf", 0)
    # PLINK applies --chr as a load-time filter and doesn't log a dedicated
    # removal count for it, so back it out arithmetically from the totals.
    removed_autosomal = n_in - n_out - removed_missing - removed_hwe - removed_maf

    logger.info(
        "SNP QC: %d in -> %d out (removed: autosomal=%s, missing=%s, hwe=%s, maf=%s)",
        n_in, n_out, removed_autosomal, removed_missing, removed_hwe, removed_maf,
    )

    summary = {
        "stage": "snp_qc",
        "variants_in": n_in,
        "variants_out": n_out,
        "variants_removed_autosomal_filter": removed_autosomal,
        "variants_removed_missing": removed_missing,
        "variants_removed_hwe": removed_hwe,
        "variants_removed_maf": removed_maf,
        "params": {"geno": args.geno, "maf": args.maf, "hwe": args.hwe, "autosomal_only": args.autosomal_only},
    }
    os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
