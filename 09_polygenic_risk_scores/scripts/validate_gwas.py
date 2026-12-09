#!/usr/bin/env python3
"""validate_gwas.py — QC checks on raw base GWAS summary statistics, and
standardize to the schema PRSice-2 is pointed at directly:
    SNP  CHR  POS  A1  A2  BETA  SE  P  N

Hard failures (exit 1):
  - File missing or empty
  - Required column absent
  - Zero rows after reading
  - Allele column entirely non-ACGT
  - >50% of rows have non-numeric/out-of-range BETA, SE, or P (this file is
    likely broken, not just sparsely missing — MR-MEGA meta-regression
    output in particular can legitimately leave 10-40% of SNPs without a
    beta_0/se_0 when too few cohorts cover them ("SmallCohortCount"), which
    is only a warning here, not a failure)

Soft warnings (exit 0 + [WARNING] lines):
  - Possible OR scale (median |BETA| suspicious)
  - Low N (< 1000)
  - Moderate (1-50%) missingness in BETA/SE/P
"""

import argparse
import gzip
import os
import sys
import datetime

import pandas as pd
import numpy as np


VALID_ALLELES = set("ACGT")


def open_file(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input",          required=True)
    p.add_argument("--base",           required=True)
    p.add_argument("--chr-col",        required=True)
    p.add_argument("--pos-col",        required=True)
    p.add_argument("--rsid-col",       required=True)
    p.add_argument("--rsid-extract",   default="False")
    p.add_argument("--a1-col",         required=True)
    p.add_argument("--a2-col",         required=True)
    p.add_argument("--beta-col",       required=True)
    p.add_argument("--se-col",         required=True)
    p.add_argument("--p-col",          required=True)
    p.add_argument("--n-col",          default="")
    p.add_argument("--n-samples",      default="")
    p.add_argument("--trait-type",     default="binary")
    p.add_argument("--effect-scale",   choices=("beta", "or"), default="beta")
    p.add_argument("--exclude-ambiguous", default="False")
    p.add_argument("--output-report",  required=True)
    p.add_argument("--output-standardized", default="")
    p.add_argument("--done",           required=True)
    return p.parse_args()


def _as_bool(value):
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def _write_standardized(df, args, log):
    snp = df[args.rsid_col].astype(str)
    if _as_bool(args.rsid_extract):
        snp = snp.str.split("_").str[-1]

    if args.n_col and args.n_col in df.columns:
        n_vals = pd.to_numeric(df[args.n_col], errors="coerce")
    elif args.n_samples:
        try:
            n_const = float(args.n_samples)
        except ValueError:
            n_const = np.nan
        n_vals = pd.Series([n_const] * len(df), index=df.index)
    else:
        n_vals = pd.Series([np.nan] * len(df), index=df.index)

    # CHR/POS as pandas' nullable Int64: plain "1" not "1.0". A normal
    # int64/float64 column can't hold NaN without becoming float64 (which
    # then renders EVERY value, including valid autosomes, as "1.0" — PRSice
    # doesn't recognize that as chromosome 1 and silently drops the SNP).
    # This bites any base file that has real non-numeric CHR entries (e.g.
    # sex chromosomes coded "X"/"Y"), which forces the NaN-coercion path.
    chr_vals = pd.to_numeric(df[args.chr_col], errors="coerce").astype("Int64")
    pos_vals = pd.to_numeric(df[args.pos_col], errors="coerce").astype("Int64")

    effect = pd.to_numeric(df[args.beta_col], errors="coerce")
    if args.effect_scale == "or":
        effect = np.log(effect.where(effect > 0))

    standardized = pd.DataFrame({
        "SNP": snp,
        "CHR": chr_vals,
        "POS": pos_vals,
        "A1": df[args.a1_col].astype(str).str.upper().str.strip(),
        "A2": df[args.a2_col].astype(str).str.upper().str.strip(),
        "BETA": effect,
        "SE": pd.to_numeric(df[args.se_col], errors="coerce"),
        "P": pd.to_numeric(df[args.p_col], errors="coerce"),
        "N": n_vals,
    })

    # Drop rows unusable for PRSice regardless (missing SNP id, allele, or
    # effect size) — keeps the standardized file itself already PRSice-clean.
    before = len(standardized)
    standardized = standardized.dropna(subset=["SNP", "CHR", "POS", "A1", "A2", "BETA", "SE", "P"])
    dropped_missing = before - len(standardized)

    dropped_ambiguous = 0
    if _as_bool(args.exclude_ambiguous):
        before_ambiguous = len(standardized)
        pairs = standardized["A1"] + standardized["A2"]
        standardized = standardized[~pairs.isin({"AT", "TA", "CG", "GC"})]
        dropped_ambiguous = before_ambiguous - len(standardized)

    # PRSice hard-fails on duplicate SNP IDs (common in VCF-derived files at
    # multi-allelic sites, where more than one row shares the same rsID). We
    # can't safely pick which row is "correct" for that rsID, so drop every
    # row sharing a duplicated ID rather than arbitrarily keeping one.
    before_dup = len(standardized)
    dup_mask = standardized["SNP"].duplicated(keep=False)
    n_dup_ids = standardized.loc[dup_mask, "SNP"].nunique()
    standardized = standardized[~dup_mask]
    dropped_dup = before_dup - len(standardized)

    os.makedirs(os.path.dirname(args.output_standardized) or ".", exist_ok=True)
    standardized.to_csv(args.output_standardized, sep="\t", index=False)
    log(f"  [✓] Wrote standardized GWAS table: {args.output_standardized} "
        f"({len(standardized):,} rows kept, {dropped_missing:,} dropped for missing values, "
        f"{dropped_ambiguous:,} strand-ambiguous dropped, "
        f"{dropped_dup:,} dropped for {n_dup_ids:,} duplicated SNP IDs; "
        f"effect scale={args.effect_scale})")


def check(condition, msg, hard=True):
    if condition:
        print(f"  [✓] {msg}")
        return True
    if hard:
        print(f"  [✗] FAIL: {msg}", file=sys.stderr)
        return False
    print(f"  [WARNING] {msg}")
    return True


def main():
    args = parse_args()
    lines = []

    def log(msg=""):
        lines.append(msg)
        print(msg)

    log(f"=== Validation report: {args.base} ===")
    log(f"Generated: {datetime.datetime.now().isoformat()}")
    log(f"File: {args.input}")
    log()

    hard_fail = False

    if not os.path.exists(args.input):
        log(f"  [✗] FAIL: File not found: {args.input}")
        _write_report(args.output_report, lines)
        sys.exit(1)
    if os.path.getsize(args.input) == 0:
        log("  [✗] FAIL: File is empty")
        _write_report(args.output_report, lines)
        sys.exit(1)
    log("  [✓] File exists and is non-empty")

    try:
        df = pd.read_csv(args.input, sep="\t", low_memory=False)
    except Exception as exc:
        log(f"  [✗] FAIL: Could not read file: {exc}")
        _write_report(args.output_report, lines)
        sys.exit(1)

    if len(df) == 0:
        log("  [✗] FAIL: File has zero rows after reading")
        _write_report(args.output_report, lines)
        sys.exit(1)

    log(f"  [✓] Loaded {len(df):,} rows")

    required = {
        "CHR":  args.chr_col,
        "POS":  args.pos_col,
        "RSID": args.rsid_col,
        "A1":   args.a1_col,
        "A2":   args.a2_col,
        "BETA": args.beta_col,
        "SE":   args.se_col,
        "P":    args.p_col,
    }
    if args.n_col:
        required["N"] = args.n_col

    missing_cols = []
    for label, col in required.items():
        if col not in df.columns:
            log(f"  [✗] FAIL: Required column '{col}' ({label}) not found. "
                f"Available: {list(df.columns)}")
            missing_cols.append(col)
        else:
            log(f"  [✓] Column present: '{col}' ({label})")

    if missing_cols:
        _write_report(args.output_report, lines)
        sys.exit(1)

    for allele_col in [args.a1_col, args.a2_col]:
        alleles = df[allele_col].dropna().astype(str).str.upper()
        bad = alleles[~alleles.str.match(r'^[ACGT]+$')]
        pct_bad = 100 * len(bad) / max(len(alleles), 1)
        if pct_bad > 5:
            log(f"  [✗] FAIL: Column '{allele_col}' has {pct_bad:.1f}% non-ACGT values")
            hard_fail = True
        elif pct_bad > 0:
            log(f"  [WARNING] Column '{allele_col}' has {pct_bad:.2f}% non-ACGT values (minor)")
        else:
            log(f"  [✓] Allele column '{allele_col}': all ACGT")

    beta = pd.to_numeric(df[args.beta_col], errors="coerce")
    n_bad_beta = beta.isna().sum()
    if n_bad_beta > 0.50 * len(df):
        log(f"  [✗] FAIL: BETA column has {n_bad_beta:,} non-numeric values (>50%)")
        hard_fail = True
    elif n_bad_beta > 0.01 * len(df):
        log(f"  [WARNING] BETA column has {n_bad_beta:,} non-numeric values "
            f"({100 * n_bad_beta / len(df):.1f}%) — rows dropped from the standardized output")
    else:
        log(f"  [✓] BETA is numeric ({n_bad_beta} non-numeric values)")

    med_beta = beta.abs().median()
    if med_beta > 1.5 or (med_beta < 0.1 and med_beta > 0):
        log(f"  [WARNING] Median |BETA|={med_beta:.4f} — possible OR scale. "
            "PRSice expects log-OR/beta (use --or if this is really OR-scale).")
    else:
        log(f"  [✓] Median |BETA| = {med_beta:.4f} (looks like log-scale)")

    se = pd.to_numeric(df[args.se_col], errors="coerce")
    n_bad_se = (se <= 0).sum() + se.isna().sum()
    if n_bad_se > 0.50 * len(df):
        log(f"  [✗] FAIL: SE column has {n_bad_se:,} values <= 0 or non-numeric (>50%)")
        hard_fail = True
    elif n_bad_se > 0.01 * len(df):
        log(f"  [WARNING] SE column has {n_bad_se:,} values <= 0 or non-numeric "
            f"({100 * n_bad_se / len(df):.1f}%) — rows dropped from the standardized output")
    else:
        log(f"  [✓] SE > 0 for {(len(df)-n_bad_se):,} SNPs")

    pval = pd.to_numeric(df[args.p_col], errors="coerce")
    n_bad_p = ((pval <= 0) | (pval > 1)).sum() + pval.isna().sum()
    if n_bad_p > 0.50 * len(df):
        log(f"  [✗] FAIL: P-value column has {n_bad_p:,} values outside (0,1] (>50%)")
        hard_fail = True
    elif n_bad_p > 0.01 * len(df):
        log(f"  [WARNING] P-value column has {n_bad_p:,} values outside (0,1] "
            f"({100 * n_bad_p / len(df):.1f}%) — rows dropped from the standardized output")
    else:
        log(f"  [✓] P-values in (0,1] for {(len(df)-n_bad_p):,} SNPs")

    if args.n_col and args.n_col in df.columns:
        n_vals = pd.to_numeric(df[args.n_col], errors="coerce")
        median_n = n_vals.median()
        bad_n = (n_vals <= 0).sum() + n_vals.isna().sum()
        if bad_n > 0.01 * len(df):
            log(f"  [WARNING] N column has {bad_n:,} values <= 0 or missing")
        else:
            log(f"  [✓] N column: median N = {median_n:,.0f}")
        if median_n < 1000:
            log(f"  [WARNING] Median N = {median_n:.0f} is very low (< 1000)")
    elif args.n_samples:
        log(f"  [✓] Fixed N = {args.n_samples} (no per-SNP N column)")
    else:
        log("  [WARNING] No N information provided (N_col or n_samples)")

    log()
    log(f"Total SNPs in file: {len(df):,}")
    log(f"Columns: {list(df.columns)}")
    log()

    if args.output_standardized:
        _write_standardized(df, args, log)
        log()

    _write_report(args.output_report, lines)

    if hard_fail:
        sys.exit(1)

    os.makedirs(os.path.dirname(args.done), exist_ok=True)
    with open(args.done, "w") as fh:
        fh.write(f"DONE: {args.base} validated at {datetime.datetime.now().isoformat()}\n")
        fh.write(f"SNPs: {len(df):,}\n")

    print(f"\nValidation PASSED for {args.base}")


def _write_report(path, lines):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
