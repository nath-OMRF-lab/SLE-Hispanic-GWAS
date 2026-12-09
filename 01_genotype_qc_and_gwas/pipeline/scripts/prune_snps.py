#!/usr/bin/env python
"""
scripts/prune_snps.py

Stage 3: LD pruning. Computes a set of approximately LD-independent SNPs
(--indep-pairwise) from the fully QC'd fileset. This SNP list is reused
downstream by both the relatedness stage and the PCA stage — LD-correlated
markers bias both IBD/relatedness estimates and principal components.

Only the prune.in variant list is a deliverable here (no --extract): the
relatedness and PCA stages each apply it to their own, different sample
sets (pre- vs post-relatedness-filtering).

Example:
    python scripts/prune_snps.py \
        --bfile results/qc_samples/LAMR_3pc \
        --window-kb 50 --step 5 --r2 0.2 \
        --plink plink.exe \
        --out results/pruned/LAMR_3pc \
        --summary-json results/pruned/LAMR_3pc.summary.json
"""
import argparse
import json
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_bim_lines, run_plink  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="Input PLINK bfile prefix (post SNP+sample QC)")
    p.add_argument("--window-kb", type=int, required=True, help="LD pruning window size, kb")
    p.add_argument("--step", type=int, required=True, help="LD pruning step size, variant count")
    p.add_argument("--r2", type=float, required=True, help="LD pruning r2 threshold")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--out", required=True, help="Output prefix for .prune.in/.prune.out")
    p.add_argument("--summary-json", required=True, help="Where to write the summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_in = count_bim_lines(args.bfile + ".bim")
    logger.info("Pruning: %d variants in %s", n_in, args.bfile)

    run_plink(
        args.plink,
        ["--bfile", args.bfile, "--indep-pairwise", f"{args.window_kb}kb", str(args.step), str(args.r2)],
        args.out,
    )

    prune_in = args.out + ".prune.in"
    with open(prune_in) as fh:
        n_kept = sum(1 for _ in fh)
    logger.info("Pruning: %d variants in -> %d LD-pruned variants kept", n_in, n_kept)

    summary = {
        "stage": "prune",
        "variants_in": n_in,
        "variants_kept": n_kept,
        "params": {"window_kb": args.window_kb, "step": args.step, "r2": args.r2},
    }
    os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
