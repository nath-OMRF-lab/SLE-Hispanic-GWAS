#!/usr/bin/env python3
"""Harmonize standardized GWAS alleles to ref-panel SNP list alleles.

The snplist must provide SNP, A1, A2 (header or first 3 tab-separated columns).
Output keeps GWAS schema:
    SNP  CHR  POS  A1  A2  BETA  SE  P  N
and enforces A1/A2 to match ref panel orientation.
"""

import argparse
import datetime
import os

import pandas as pd


REQUIRED = ["SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N"]
AMBIGUOUS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# NOTE: HLA exclusion (chr6:25-34Mb) and chi^2 outlier filtering (chisq-max 80)
# are intentionally NOT applied here. Apply them in munge_sumstats.py so that
# pre-LDSC diagnostics reflect the true unfiltered data state.


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--snplist", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--done", required=True)
    return p.parse_args()


def complement(s):
    return s.astype(str).str.upper().map(lambda x: "".join(COMP.get(ch, "N") for ch in x))


def load_snplist(path):
    # Try headered format first.
    snp_df = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    if {"SNP", "A1", "A2"}.issubset(set(snp_df.columns)):
        out = snp_df[["SNP", "A1", "A2"]].copy()
    else:
        raw = pd.read_csv(path, sep="\t", comment="#", header=None, low_memory=False)
        if raw.shape[1] < 3:
            raise ValueError(f"snplist must contain at least 3 columns: {path}")
        out = raw.iloc[:, :3].copy()
        out.columns = ["SNP", "A1", "A2"]

    out["SNP"] = out["SNP"].astype(str).str.strip()
    out["A1"] = out["A1"].astype(str).str.upper().str.strip()
    out["A2"] = out["A2"].astype(str).str.upper().str.strip()
    out = out[out["SNP"].str.startswith("rs", na=False)]
    out = out.dropna(subset=["SNP", "A1", "A2"])\
             .drop_duplicates(subset=["SNP"], keep="first")
    return out


def main():
    args = parse_args()
    gwas = pd.read_csv(args.input, sep="\t", low_memory=False)

    missing = [c for c in REQUIRED if c not in gwas.columns]
    if missing:
        raise ValueError(f"Missing required GWAS columns: {missing}")

    for col in ["SNP", "A1", "A2"]:
        gwas[col] = gwas[col].astype(str).str.strip()
    gwas["A1"] = gwas["A1"].str.upper()
    gwas["A2"] = gwas["A2"].str.upper()

    panel = load_snplist(args.snplist).rename(columns={"A1": "A1_ref", "A2": "A2_ref"})
    rank = {snp: i for i, snp in enumerate(panel["SNP"].tolist())}

    merged = gwas.merge(panel, on="SNP", how="inner")

    a1, a2 = merged["A1"], merged["A2"]
    r1, r2 = merged["A1_ref"], merged["A2_ref"]
    a1c, a2c = complement(a1), complement(a2)

    matched = (a1 == r1) & (a2 == r2)
    swapped = (a1 == r2) & (a2 == r1)
    comp_matched = (a1c == r1) & (a2c == r2)
    comp_swapped = (a1c == r2) & (a2c == r1)

    keep = matched | swapped | comp_matched | comp_swapped
    harmonized = merged[keep].copy()

    # BUG 1 FIX: save original GWAS alleles BEFORE overwriting with ref panel,
    # so the palindromic check below tests what the GWAS actually reported.
    harmonized["_A1_orig"] = harmonized["A1"]
    harmonized["_A2_orig"] = harmonized["A2"]

    # PERF FIX: vectorized flip_mask — avoids slow row-wise apply on ~1M rows.
    # Swapped: GWAS A1==ref A2 and GWAS A2==ref A1.
    # Comp-swapped: complement(GWAS A1)==ref A2 and complement(GWAS A2)==ref A1.
    h_a1  = harmonized["A1"]
    h_a2  = harmonized["A2"]
    h_r1  = harmonized["A1_ref"]
    h_r2  = harmonized["A2_ref"]
    h_a1c = complement(h_a1)
    h_a2c = complement(h_a2)
    flip_mask = ((h_a1 == h_r2) & (h_a2 == h_r1)) | \
                ((h_a1c == h_r2) & (h_a2c == h_r1))
    harmonized.loc[flip_mask, "BETA"] = -harmonized.loc[flip_mask, "BETA"]
    harmonized["A1"] = harmonized["A1_ref"]
    harmonized["A2"] = harmonized["A2_ref"]

    # Remove unresolved and keep list order.
    harmonized["_rank"] = harmonized["SNP"].map(rank)
    harmonized = harmonized.sort_values("_rank")
    harmonized = harmonized.drop_duplicates(subset=["SNP"], keep="first")

    # PERF FIX: vectorized palindromic check on ORIGINAL GWAS alleles (before ref overwrite).
    # Checks the 4 ambiguous pairs: A/T, T/A, C/G, G/C.
    pal_mask = (
        ((harmonized["_A1_orig"] == "A") & (harmonized["_A2_orig"] == "T")) |
        ((harmonized["_A1_orig"] == "T") & (harmonized["_A2_orig"] == "A")) |
        ((harmonized["_A1_orig"] == "C") & (harmonized["_A2_orig"] == "G")) |
        ((harmonized["_A1_orig"] == "G") & (harmonized["_A2_orig"] == "C"))
    )
    pal_count = int(pal_mask.sum())
    harmonized = harmonized[~pal_mask]

    # BUG 2 FIX: HLA exclusion and chisq filtering are removed from this step.
    # Harmonization should only enforce allele orientation and remove ambiguous SNPs.
    # Apply HLA exclusion and --chisq-max at the munge_sumstats / ldsc stage instead,
    # so that pre-LDSC diagnostics (lambda GC, intercept) reflect the true data state.
    hla_count = 0   # kept for report transparency
    chisq_count = 0

    out = harmonized[REQUIRED].copy()

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)

    unresolved = int(len(merged) - keep.sum())
    os.makedirs(os.path.dirname(args.report) or ".", exist_ok=True)
    with open(args.report, "w") as fh:
        fh.write(f"Generated: {datetime.datetime.now().isoformat()}\n")
        fh.write(f"Input table: {args.input}\n")
        fh.write(f"Ref panel snplist: {args.snplist}\n")
        fh.write(f"Rows in input: {len(gwas):,}\n")
        fh.write(f"Rows after SNP merge: {len(merged):,}\n")
        fh.write(f"Matched orientation: {int(matched.sum()):,}\n")
        fh.write(f"Swapped orientation (beta flipped): {int(swapped.sum()):,}\n")
        fh.write(f"Complement matched: {int(comp_matched.sum()):,}\n")
        fh.write(f"Complement swapped (beta flipped): {int(comp_swapped.sum()):,}\n")
        fh.write(f"Unresolved removed: {unresolved:,}\n")
        fh.write(f"Palindromic (A/T, C/G) removed (checked on original GWAS alleles): {pal_count:,}\n")
        fh.write(f"HLA region removed: 0 (deferred to munge/ldsc step)\n")
        fh.write(f"Chi^2 outliers removed: 0 (deferred to munge/ldsc step)\n")
        fh.write(f"Final harmonized rows: {len(out):,}\n")
        fh.write(f"A1/A2 enforced to match ref panel: yes\n")
        fh.write(f"NOTE: Apply --chisq-max 80, --maf 0.05, HLA exclusion, and\n")
        fh.write(f"      --merge-alleles w_hm3.snplist in munge_sumstats.py before ldsc --h2.\n")

    os.makedirs(os.path.dirname(args.done) or ".", exist_ok=True)
    with open(args.done, "w") as fh:
        fh.write("DONE: harmonize_to_refpanel\n")
        fh.write(f"Output: {args.output}\n")
        fh.write(f"Rows: {len(out):,}\n")


if __name__ == "__main__":
    main()