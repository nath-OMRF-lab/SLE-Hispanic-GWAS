#!/usr/bin/env python3
"""get_n.py — Read the N column from a harmonized TSV and print the median integer.

Usage:
    python3 scripts/get_n.py results/01_harmonized/TRAIT.tsv
"""
import sys
import pandas as pd

path = sys.argv[1]
df = pd.read_csv(path, sep="\t", usecols=["N"])
n_vals = pd.to_numeric(df["N"], errors="coerce").dropna()
if len(n_vals) == 0:
    print("ERROR: N column has no valid values", file=sys.stderr)
    sys.exit(1)
print(int(n_vals.median()))
