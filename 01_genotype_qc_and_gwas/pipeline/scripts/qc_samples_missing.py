#!/usr/bin/env python
"""
scripts/qc_samples_missing.py

Stage 2: sample-level QC by genotype missingness. Drops samples with a
missing-call rate above --mind from the SNP-QC'd fileset produced by
qc_snps.py.

Example:
    python scripts/qc_samples_missing.py \
        --bfile results/qc_snps/LAMR_3pc \
        --mind 0.05 \
        --plink plink.exe \
        --out results/qc_samples/LAMR_3pc \
        --summary-json results/qc_samples/LAMR_3pc.summary.json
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
    p.add_argument("--bfile", required=True, help="Input PLINK bfile prefix (post SNP-QC)")
    p.add_argument("--mind", type=float, required=True, help="Max per-sample missingness")
    p.add_argument("--plink", required=True, help="Path to plink executable")
    p.add_argument("--out", required=True, help="Output PLINK bfile prefix")
    p.add_argument("--summary-json", required=True, help="Where to write the QC summary JSON")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    n_in = count_fam_lines(args.bfile + ".fam")
    logger.info("Sample QC: %d samples in %s", n_in, args.bfile)

    log_text = run_plink(args.plink, ["--bfile", args.bfile, "--mind", str(args.mind), "--make-bed"], args.out)
    counts = parse_plink_log(log_text)
    n_out = count_fam_lines(args.out + ".fam")

    logger.info("Sample QC: %d in -> %d out (removed for missingness=%s)", n_in, n_out, counts.get("samples_removed_mind", 0))

    summary = {
        "stage": "sample_qc_missing",
        "samples_in": n_in,
        "samples_out": n_out,
        "samples_removed_mind": counts.get("samples_removed_mind", 0),
        "params": {"mind": args.mind},
    }
    os.makedirs(os.path.dirname(args.summary_json), exist_ok=True)
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
