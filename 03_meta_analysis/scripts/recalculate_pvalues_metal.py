#!/usr/bin/env python
"""Recalculate METAL's P-value at full float64 precision from Effect/StdErr
(METAL-track counterpart of recalculate_pvalues.py - METAL computes p from a
Z-score via the normal distribution rather than MR-MEGA's chi-square, but
can hit the same kind of extreme-tail precision limits, so this recomputes
it directly with scipy for consistency and safety).

    Z = Effect / StdErr
    P-value = 2 * norm.sf(|Z|)

The full result is sorted by chromosome/position (in place), and two
simplified derived files are written, both also sorted:

    chr, ea, nea, pos, pvalue, beta, se
    (beta/se = METAL's Effect/StdErr - METAL only ever produces one overall
    effect estimate, unlike MR-MEGA's ancestry-axis decomposition, so there's
    no beta_0-style ambiguity here)

  - metal.simple.tsv.gz               all SNPs
  - metal.simple.p5e-3.tsv.gz         only pvalue < simple_export_pvalue_threshold (5e-3 default)

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/recalculate_pvalues_metal.py --target genomewide_common_maf05

Reads:  results/<target>/metal/metal_output1.tbl
Writes: results/<target>/pvalue_recalc_metal/metal.recalculated.result   (sorted by chr, pos)
        results/<target>/pvalue_recalc_metal/metal.simple.tsv.gz
        results/<target>/pvalue_recalc_metal/metal.simple.p5e-3.tsv.gz
        results/<target>/logs/pvalue_recalc_metal.log
        results/<target>/done/pvalue_recalc_metal.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import norm

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402

FLOAT64_MIN_POSITIVE = 1e-323
SIMPLE_COLUMN_RENAME = {
    "Chromosome": "chr",
    "Allele1": "ea",
    "Allele2": "nea",
    "Position": "pos",
    "P-value": "pvalue",
    "Effect": "beta",
    "StdErr": "se",
}


def _chrom_sort_key(chrom: pd.Series) -> pd.Series:
    order = {"X": 1000, "Y": 1001, "MT": 1002, "M": 1002}

    def key(c):
        s = str(c)
        if s.isdigit():
            return (0, int(s), "")
        if s.upper() in order:
            return (0, order[s.upper()], "")
        return (1, 0, s)

    return chrom.map(key)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", required=True, help="target name from analysis.yaml")
    parser.add_argument(
        "--config-dir", default="config", help="directory containing the 3 config yaml files"
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cfg = load_config(args.config_dir)

    if args.target not in cfg["targets"]:
        raise ConfigError(f"unknown target '{args.target}' (known: {list(cfg['targets'])})")
    target = cfg["targets"][args.target]

    result_path = target["output_dir"] / "metal" / "metal_output1.tbl"
    if not result_path.is_file():
        raise ConfigError(f"expected {result_path} not found (run the metal step first)")

    out_dir = target["output_dir"] / "pvalue_recalc_metal"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"reading {result_path}")
    df = pd.read_csv(result_path, sep="\t")

    missing = [c for c in ("Effect", "StdErr", "P-value") if c not in df.columns]
    if missing:
        raise ConfigError(f"{result_path} is missing expected column(s): {missing}")

    z = df["Effect"] / df["StdErr"]
    recalculated = 2 * norm.sf(z.abs())
    n_underflow = int((recalculated == 0.0).sum())
    if n_underflow:
        recalculated[recalculated == 0.0] = FLOAT64_MIN_POSITIVE
    n_changed = int((df["P-value"].astype(str) != pd.Series(recalculated).astype(str)).sum())
    log(
        f"  P-value: recalculated {len(df)} values "
        f"({n_changed} differ from metal's own value, {n_underflow} floored to {FLOAT64_MIN_POSITIVE})"
    )
    df["P-value"] = recalculated

    log("sorting by chromosome, position")
    sort_key = _chrom_sort_key(df["Chromosome"])
    df = df.assign(_chr_sort=sort_key).sort_values(
        by=["_chr_sort", "Position"], kind="mergesort"
    ).drop(columns="_chr_sort").reset_index(drop=True)

    out_path = out_dir / "metal.recalculated.result"
    df.to_csv(out_path, sep="\t", index=False)
    log(f"wrote {out_path} (sorted)")

    missing_simple = [c for c in SIMPLE_COLUMN_RENAME if c not in df.columns]
    if missing_simple:
        raise ConfigError(f"{result_path} is missing expected column(s) for simple export: {missing_simple}")
    simple = df[list(SIMPLE_COLUMN_RENAME)].rename(columns=SIMPLE_COLUMN_RENAME)
    simple["ea"] = simple["ea"].str.upper()
    simple["nea"] = simple["nea"].str.upper()

    simple_path = out_dir / "metal.simple.tsv.gz"
    simple.to_csv(simple_path, sep="\t", index=False, compression="gzip")
    log(f"wrote {simple_path} ({len(simple)} SNPs, sorted)")

    threshold = target["simple_export_pvalue_threshold"]
    simple_filtered = simple[simple["pvalue"] < threshold]
    filtered_path = out_dir / "metal.simple.p5e-3.tsv.gz"
    simple_filtered.to_csv(filtered_path, sep="\t", index=False, compression="gzip")
    log(f"wrote {filtered_path} ({len(simple_filtered)} of {len(simple)} SNPs with pvalue < {threshold}, sorted)")

    log_path = log_dir / "pvalue_recalc_metal.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "pvalue_recalc_metal.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
