#!/usr/bin/env python3
"""validate_target.py — QC checks on a target PLINK genotype fileset
(.bed/.bim/.fam) used for PRS scoring.

Hard failures (exit 1):
  - .bed/.bim/.fam missing or empty
  - .fam has zero rows
  - binary trait_type but the .fam phenotype column (col 6) has fewer than
    2 distinct case/control values when pheno_source is "fam"

Soft warnings (exit 0 + [WARNING] lines):
  - Small sample size (< 500) — clumping/PRS regression may be unstable
  - Case or control count < 100 for a binary trait
"""

import argparse
import os
import sys
import datetime


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--bed-prefix",     required=True)
    p.add_argument("--target",         required=True)
    p.add_argument("--trait-type",     default="binary")
    p.add_argument("--pheno-source",   default="fam")
    p.add_argument("--output-report",  required=True)
    p.add_argument("--done",           required=True)
    return p.parse_args()


def main():
    args = parse_args()
    lines = []

    def log(msg=""):
        lines.append(msg)
        print(msg)

    log(f"=== Validation report: target {args.target} ===")
    log(f"Generated: {datetime.datetime.now().isoformat()}")
    log(f"PLINK prefix: {args.bed_prefix}")
    log()

    hard_fail = False
    bed, bim, fam = f"{args.bed_prefix}.bed", f"{args.bed_prefix}.bim", f"{args.bed_prefix}.fam"

    for label, path in [("bed", bed), ("bim", bim), ("fam", fam)]:
        if not os.path.exists(path):
            log(f"  [✗] FAIL: .{label} file not found: {path}")
            hard_fail = True
        elif os.path.getsize(path) == 0:
            log(f"  [✗] FAIL: .{label} file is empty: {path}")
            hard_fail = True
        else:
            log(f"  [✓] .{label} file present: {path}")

    if hard_fail:
        _write_report(args.output_report, lines)
        sys.exit(1)

    n_snps = sum(1 for _ in open(bim))
    log(f"  [✓] {n_snps:,} variants in .bim")

    fam_rows = [line.rstrip("\n").split() for line in open(fam) if line.strip()]
    n_samples = len(fam_rows)
    if n_samples == 0:
        log("  [✗] FAIL: .fam has zero samples")
        _write_report(args.output_report, lines)
        sys.exit(1)
    log(f"  [✓] {n_samples:,} samples in .fam")

    if n_samples < 500:
        log(f"  [WARNING] Small target sample size (N={n_samples}) — PRS regression "
            "and best-threshold selection may be unstable")

    if args.trait_type == "binary" and args.pheno_source == "fam":
        pheno_col = [row[5] for row in fam_rows if len(row) >= 6]
        n_case = sum(1 for v in pheno_col if v == "2")
        n_control = sum(1 for v in pheno_col if v == "1")
        n_missing = sum(1 for v in pheno_col if v not in ("1", "2"))
        log(f"  Phenotype (.fam col 6): {n_case:,} cases (2), {n_control:,} controls (1), "
            f"{n_missing:,} missing/other")
        if n_case == 0 or n_control == 0:
            log("  [✗] FAIL: binary trait_type but .fam phenotype column has only one "
                "case/control class (or all missing) — cannot fit a case-control model")
            hard_fail = True
        else:
            if n_case < 100:
                log(f"  [WARNING] Low case count (N={n_case}) — unstable effect estimates likely")
            if n_control < 100:
                log(f"  [WARNING] Low control count (N={n_control}) — unstable effect estimates likely")

    log()
    log(f"Total variants: {n_snps:,}")
    log(f"Total samples: {n_samples:,}")
    log()

    _write_report(args.output_report, lines)

    if hard_fail:
        sys.exit(1)

    os.makedirs(os.path.dirname(args.done), exist_ok=True)
    with open(args.done, "w") as fh:
        fh.write(f"DONE: {args.target} validated at {datetime.datetime.now().isoformat()}\n")
        fh.write(f"Samples: {n_samples:,}\n")
        fh.write(f"Variants: {n_snps:,}\n")

    print(f"\nValidation PASSED for target {args.target}")


def _write_report(path, lines):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
