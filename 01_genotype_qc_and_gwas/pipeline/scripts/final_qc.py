#!/usr/bin/env python
"""
scripts/final_qc.py

Stage 5: apply the relatedness keep-list to the full (un-pruned) SNP-QC'd
and sample-QC'd fileset, producing the final analysis-ready dataset: full
marker set, unrelated samples only. This is the fileset used both for PCA
(after re-extracting the pruned SNP list) and for the GWAS association
test itself.

Example:
    python scripts/final_qc.py \
        --bfile results/qc_samples/LAMR_3pc \
        --keep results/relatedness/LAMR_3pc.fam \
        --plink plink.exe \
        --out results/qc_final/LAMR_3pc \
        --summary-json results/qc_final/LAMR_3pc.summary.json
"""
import argparse
import json
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_bed_cases_controls, count_bim_lines, count_fam_lines, run_plink  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="Input PLINK bfile prefix (post SNP+sample QC, full marker set)")
    p.add_argument("--keep", required=True, help="Unrelated-sample keep-list (.fam) from relatedness.py")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--out", required=True, help="Output PLINK bfile prefix: the final analysis-ready dataset")
    p.add_argument("--summary-json", required=True, help="Where to write the summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_in = count_fam_lines(args.bfile + ".fam")

    run_plink(args.plink, ["--bfile", args.bfile, "--keep", args.keep, "--make-bed"], args.out)

    n_out = count_fam_lines(args.out + ".fam")
    n_variants = count_bim_lines(args.out + ".bim")
    n_cases, n_controls, n_missing_pheno = count_bed_cases_controls(args.out + ".fam")

    logger.info(
        "Final QC dataset: %d samples (%d cases, %d controls, %d missing phenotype), %d variants",
        n_out, n_cases, n_controls, n_missing_pheno, n_variants,
    )

    summary = {
        "stage": "final_qc",
        "samples_in": n_in,
        "samples_out": n_out,
        "variants": n_variants,
        "n_cases": n_cases,
        "n_controls": n_controls,
        "n_missing_phenotype": n_missing_pheno,
    }
    os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
