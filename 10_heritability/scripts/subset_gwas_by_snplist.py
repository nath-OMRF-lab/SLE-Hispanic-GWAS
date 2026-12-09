#!/usr/bin/env python3
"""Subset standardized GWAS table to SNPs in a provided list, preserving list order.

Input table must contain at least these columns:
    SNP  CHR  POS  A1  A2  BETA  SE  P  N
"""

import argparse
import os
import datetime

import pandas as pd


REQUIRED_COLS = ["SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--snplist", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--done", required=True)
    return p.parse_args()


def load_snplist(path):
    with open(path, "r") as fh:
        raw = [line.strip() for line in fh if line.strip()]

    # Keep only rsids from first column and preserve first occurrence order.
    parsed = []
    for line in raw:
        first = line.split("\t", 1)[0].strip()
        parsed.append(first)

    seen = set()
    ordered = []
    for snp in parsed:
        if not snp.startswith("rs"):
            continue
        if snp in seen:
            continue
        seen.add(snp)
        ordered.append(snp)
    return ordered


def main():
    args = parse_args()

    df = pd.read_csv(args.input, sep="\t", low_memory=False)

    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"Input is missing required columns: {missing}")

    snplist = load_snplist(args.snplist)
    if len(snplist) == 0:
        raise ValueError(f"SNP list is empty after filtering: {args.snplist}")

    # Build an order map from snplist and subset to matching SNPs.
    rank = {snp: idx for idx, snp in enumerate(snplist)}
    subset = df[df["SNP"].isin(rank)].copy()
    subset["_order"] = subset["SNP"].map(rank)

    # If GWAS has duplicate SNP rows, keep first one in table after order sort.
    subset = subset.sort_values("_order").drop_duplicates(subset=["SNP"], keep="first")
    subset = subset.drop(columns=["_order"])

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    subset.to_csv(args.output, sep="\t", index=False)

    os.makedirs(os.path.dirname(args.report) or ".", exist_ok=True)
    with open(args.report, "w") as fh:
        fh.write(f"Generated: {datetime.datetime.now().isoformat()}\n")
        fh.write(f"Input table: {args.input}\n")
        fh.write(f"SNP list: {args.snplist}\n")
        fh.write(f"SNPs in list (unique rsids): {len(snplist):,}\n")
        fh.write(f"Rows in input: {len(df):,}\n")
        fh.write(f"Rows in subset: {len(subset):,}\n")

    os.makedirs(os.path.dirname(args.done) or ".", exist_ok=True)
    with open(args.done, "w") as fh:
        fh.write("DONE: subset_gwas_by_snplist\n")
        fh.write(f"Output: {args.output}\n")
        fh.write(f"Rows: {len(subset):,}\n")


if __name__ == "__main__":
    main()
