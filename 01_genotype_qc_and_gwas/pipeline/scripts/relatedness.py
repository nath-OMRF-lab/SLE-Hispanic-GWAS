#!/usr/bin/env python
"""
scripts/relatedness.py

Stage 4: relatedness filtering. Using the LD-pruned SNP set, computes
pairwise relatedness (PLINK's --rel-cutoff, which greedily removes the
minimal set of samples needed so every remaining pair falls below the
cutoff) and writes out a keep-list of unrelated individuals. It only
determines *which* individuals to keep — the variant set (still full,
un-pruned) is unaffected here; final_qc.py applies this keep-list to the
full marker set.

Example:
    python scripts/relatedness.py \
        --bfile results/qc_samples/LAMR_3pc \
        --extract results/pruned/LAMR_3pc.prune.in \
        --rel-cutoff 0.125 \
        --plink plink.exe \
        --out results/relatedness/LAMR_3pc \
        --summary-json results/relatedness/LAMR_3pc.summary.json
"""
import argparse
import json
import logging
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "lib"))
from plink_utils import count_fam_lines, parse_plink_log, run_plink  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="Input PLINK bfile prefix (post SNP+sample QC, full marker set)")
    p.add_argument("--extract", required=True, help="LD-pruned variant list (.prune.in) to compute relatedness on")
    p.add_argument("--rel-cutoff", type=float, required=True, help="Pairwise relatedness cutoff")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--out", required=True, help="Output prefix; writes <out>.fam as the unrelated-sample keep-list")
    p.add_argument("--summary-json", required=True, help="Where to write the summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_in = count_fam_lines(args.bfile + ".fam")
    logger.info("Relatedness: %d samples in %s", n_in, args.bfile)

    log_text = run_plink(
        args.plink,
        ["--bfile", args.bfile, "--extract", args.extract, "--rel-cutoff", str(args.rel_cutoff), "--make-just-fam"],
        args.out,
    )
    counts = parse_plink_log(log_text)
    n_out = count_fam_lines(args.out + ".fam")

    logger.info(
        "Relatedness: %d in -> %d unrelated kept (removed=%s, rel_cutoff=%s)",
        n_in, n_out, counts.get("samples_removed_relcutoff", n_in - n_out), args.rel_cutoff,
    )

    summary = {
        "stage": "relatedness",
        "samples_in": n_in,
        "samples_kept": n_out,
        "samples_removed_related": n_in - n_out,
        "params": {"rel_cutoff": args.rel_cutoff},
    }
    os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
