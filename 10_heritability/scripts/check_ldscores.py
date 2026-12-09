#!/usr/bin/env python3
"""check_ldscores.py — Validate pre-computed LD score files for all 22 autosomes.

Checks:
  - {chr}.l2.ldscore.gz exists and is non-empty
  - {chr}.l2.M exists
  - {chr}.l2.M_5_50 exists
  - SNP column present in the ldscore.gz header

Usage:
    python3 scripts/check_ldscores.py --ld-dir resources/ld_scores/eur_w_ld_chr \
                                       --ready-file results/04_ldscores/ldscores.ready
"""

import argparse
import gzip
import os
import sys
import datetime


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--ld-dir",    required=True)
    p.add_argument("--ready-file", required=True)
    return p.parse_args()


def fmt_size(bytes_):
    if bytes_ >= 1_000_000:
        return f"{bytes_/1_000_000:.1f} MB"
    if bytes_ >= 1_000:
        return f"{bytes_/1_000:.1f} KB"
    return f"{bytes_} B"


def main():
    args = parse_args()
    errors = []
    chroms = range(1, 23)

    print(f"LD scores directory: {args.ld_dir}")
    print(f"{'CHR':>4}  {'ldscore.gz':>12}  {'M':>10}  {'M_5_50':>10}  {'SNP col':>8}")
    print("-" * 60)

    for c in chroms:
        ldscore = os.path.join(args.ld_dir, f"{c}.l2.ldscore.gz")
        m_file  = os.path.join(args.ld_dir, f"{c}.l2.M")
        m550    = os.path.join(args.ld_dir, f"{c}.l2.M_5_50")

        # Check ldscore.gz
        if not os.path.exists(ldscore):
            errors.append(f"Missing: {ldscore}")
            ld_sz = "MISSING"
        elif os.path.getsize(ldscore) == 0:
            errors.append(f"Empty: {ldscore}")
            ld_sz = "EMPTY"
        else:
            ld_sz = fmt_size(os.path.getsize(ldscore))

        # Check SNP column in header
        snp_col_ok = "N/A"
        if os.path.exists(ldscore) and os.path.getsize(ldscore) > 0:
            try:
                with gzip.open(ldscore, "rt") as fh:
                    header = fh.readline().strip().split("\t")
                snp_col_ok = "YES" if "SNP" in header else "MISSING!"
                if "SNP" not in header:
                    errors.append(f"Chr {c}: SNP column not found in header: {header[:5]}")
            except Exception as exc:
                errors.append(f"Chr {c}: Could not read header: {exc}")
                snp_col_ok = "ERR"

        # Check .M
        if not os.path.exists(m_file):
            errors.append(f"Missing: {m_file}")
            m_sz = "MISSING"
        else:
            m_sz = fmt_size(os.path.getsize(m_file))

        # Check .M_5_50
        if not os.path.exists(m550):
            errors.append(f"Missing: {m550}")
            m550_sz = "MISSING"
        else:
            m550_sz = fmt_size(os.path.getsize(m550))

        print(f"{c:>4}  {ld_sz:>12}  {m_sz:>10}  {m550_sz:>10}  {snp_col_ok:>8}")

    print()
    if errors:
        print("ERRORS:")
        for e in errors:
            print(f"  [✗] {e}")
        print()
        print("To download pre-computed EUR LD scores:")
        print("  wget https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2")
        print(f"  tar -xjf eur_w_ld_chr.tar.bz2 -C {os.path.dirname(args.ld_dir)}/")
        sys.exit(1)

    print("All LD score files validated successfully.")
    os.makedirs(os.path.dirname(args.ready_file) or ".", exist_ok=True)
    with open(args.ready_file, "w") as fh:
        fh.write(f"LD scores validated: {datetime.datetime.now().isoformat()}\n")
        fh.write(f"Directory: {args.ld_dir}\n")
        fh.write(f"Chromosomes: 1-22\n")


if __name__ == "__main__":
    main()
