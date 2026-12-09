#!/usr/bin/env python
"""
scripts/run_pca.py

Stage 6: PCA. Re-extracts the LD-pruned variant list from the final
(QC'd, unrelated-samples) dataset — the pruned bed built earlier in
prune_snps.py was still on the pre-relatedness-filtering sample set — and
runs PLINK's --pca on that subset to get eigenvectors/eigenvalues for the
final analysis samples.

Example:
    python scripts/run_pca.py \
        --bfile results/qc_final/LAMR_3pc \
        --extract results/pruned/LAMR_3pc.prune.in \
        --num-pcs 20 \
        --plink plink.exe \
        --tmp-prefix results/tmp/LAMR_3pc.pca_pruned \
        --out results/pca/LAMR_3pc \
        --summary-json results/pca/LAMR_3pc.summary.json
"""
import argparse
import json
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_bim_lines, count_fam_lines, run_plink  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="Final QC'd, unrelated-sample PLINK bfile prefix")
    p.add_argument("--extract", required=True, help="LD-pruned variant list (.prune.in)")
    p.add_argument("--num-pcs", type=int, required=True, help="Number of principal components to compute")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--tmp-prefix", required=True, help="Prefix for the intermediate pruned bfile")
    p.add_argument("--out", required=True, help="Output prefix; writes <out>.eigenvec/.eigenval")
    p.add_argument("--summary-json", required=True, help="Where to write the summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.tmp_prefix), exist_ok=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_samples = count_fam_lines(args.bfile + ".fam")

    run_plink(args.plink, ["--bfile", args.bfile, "--extract", args.extract, "--make-bed"], args.tmp_prefix)
    n_variants = count_bim_lines(args.tmp_prefix + ".bim")
    logger.info("PCA: %d samples x %d LD-pruned variants", n_samples, n_variants)

    run_plink(args.plink, ["--bfile", args.tmp_prefix, "--pca", str(args.num_pcs)], args.out)
    logger.info("PCA: wrote %s.eigenvec / .eigenval (%d PCs)", args.out, args.num_pcs)

    summary = {
        "stage": "pca",
        "samples": n_samples,
        "variants_used": n_variants,
        "num_pcs_computed": args.num_pcs,
    }
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
