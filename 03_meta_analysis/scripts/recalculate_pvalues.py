#!/usr/bin/env python
"""Recalculate MR-MEGA's three p-values at full float64 precision, for
Manhattan plotting.

MR-MEGA's own p-value columns underflow to a limited precision (around
1e-16) for very significant markers, because its internal calculation loses
precision computing the extreme upper tail of the chi-square distribution
(catastrophic cancellation in a 1 - CDF style computation). Every p-value
MR-MEGA reports is exactly recomputable from the chisq_*/ndf_* columns it
already writes, so this step redoes that calculation with
scipy.stats.chi2.sf (the chi-square survival function), which evaluates the
upper tail directly via the regularized upper incomplete gamma function
instead of subtracting from 1 - avoiding that cancellation and remaining
accurate down to float64's real range (~1e-308).

    P-value_X = chi2.sf(chisq_X, ndf_X)   for X in {association, ancestry_het, residual_het}

Any value that still underflows to exact 0.0 (true sub-1e-308 significance)
is floored to 1e-323 (float64's smallest positive value) so
-log10(p) stays finite for plotting.

The full result is then sorted by chromosome/position (in place - the
mrmega.recalculated.result file itself ends up sorted), and two simplified
derived files are written, both also sorted by chromosome/position:

    chr, ea, nea, pos, pvalue, beta, se
    (pvalue = the recalculated P-value_association; beta/se = beta_0/se_0,
    MR-MEGA's meta-regression intercept term - the ancestry-independent
    effect estimate, the closest analog to a plain meta-analysis beta)

  - mrmega.simple.tsv.gz               all SNPs
  - mrmega.simple.p5e-3.tsv.gz         only pvalue < simple_export_pvalue_threshold (5e-3 default)

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/recalculate_pvalues.py --target genomewide_common_maf05

Reads:  results/<target>/mrmega/mrmega.result
Writes: results/<target>/pvalue_recalc/mrmega.recalculated.result   (sorted by chr, pos)
        results/<target>/pvalue_recalc/mrmega.simple.tsv.gz
        results/<target>/pvalue_recalc/mrmega.simple.p5e-3.tsv.gz
        results/<target>/logs/pvalue_recalc.log
        results/<target>/done/pvalue_recalc.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import chi2

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402

PVALUE_COLUMNS = {
    "P-value_association": ("chisq_association", "ndf_association"),
    "P-value_ancestry_het": ("chisq_ancestry_het", "ndf_ancestry_het"),
    "P-value_residual_het": ("chisq_residual_het", "ndf_residual_het"),
}
FLOAT64_MIN_POSITIVE = 1e-323
SIMPLE_COLUMN_RENAME = {
    "Chromosome": "chr",
    "EA": "ea",
    "NEA": "nea",
    "Position": "pos",
    "P-value_association": "pvalue",
    "beta_0": "beta",
    "se_0": "se",
}


def _chrom_sort_key(chrom: pd.Series) -> pd.Series:
    """Numeric chromosomes sort first (1, 2, ..); X, Y, MT sort after in that
    order; anything else falls back after that, alphabetically."""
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

    result_path = target["output_dir"] / "mrmega" / "mrmega.result"
    if not result_path.is_file():
        raise ConfigError(f"expected {result_path} not found (run the mrmega step first)")

    out_dir = target["output_dir"] / "pvalue_recalc"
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

    for pcol, (chisq_col, ndf_col) in PVALUE_COLUMNS.items():
        missing = [c for c in (pcol, chisq_col, ndf_col) if c not in df.columns]
        if missing:
            raise ConfigError(f"{result_path} is missing expected column(s): {missing}")

        recalculated = chi2.sf(df[chisq_col], df[ndf_col])
        n_underflow = int((recalculated == 0.0).sum())
        if n_underflow:
            recalculated[recalculated == 0.0] = FLOAT64_MIN_POSITIVE

        n_changed = int((df[pcol] != recalculated).sum())
        log(
            f"  {pcol}: recalculated {len(df)} values "
            f"({n_changed} differ from mrmega's own value, {n_underflow} floored to {FLOAT64_MIN_POSITIVE})"
        )
        df[pcol] = recalculated

    log("sorting by chromosome, position")
    sort_key = _chrom_sort_key(df["Chromosome"])
    df = df.assign(_chr_sort=sort_key).sort_values(
        by=["_chr_sort", "Position"], kind="mergesort"
    ).drop(columns="_chr_sort").reset_index(drop=True)

    out_path = out_dir / "mrmega.recalculated.result"
    df.to_csv(out_path, sep="\t", index=False)
    log(f"wrote {out_path} (sorted)")

    missing_simple = [c for c in SIMPLE_COLUMN_RENAME if c not in df.columns]
    if missing_simple:
        raise ConfigError(f"{result_path} is missing expected column(s) for simple export: {missing_simple}")
    simple = df[list(SIMPLE_COLUMN_RENAME)].rename(columns=SIMPLE_COLUMN_RENAME)

    n_before = len(simple)
    simple = simple.dropna(subset=["pvalue"])
    n_dropped = n_before - len(simple)
    log(
        f"dropped {n_dropped} of {n_before} SNPs with no computable p-value "
        "(MR-MEGA 'SmallCohortCount' - too few cohorts for the regression) from simple export"
    )

    simple_path = out_dir / "mrmega.simple.tsv.gz"
    simple.to_csv(simple_path, sep="\t", index=False, compression="gzip")
    log(f"wrote {simple_path} ({len(simple)} SNPs, sorted)")

    threshold = target["simple_export_pvalue_threshold"]
    simple_filtered = simple[simple["pvalue"] < threshold]
    filtered_path = out_dir / "mrmega.simple.p5e-3.tsv.gz"
    simple_filtered.to_csv(filtered_path, sep="\t", index=False, compression="gzip")
    log(f"wrote {filtered_path} ({len(simple_filtered)} of {len(simple)} SNPs with pvalue < {threshold}, sorted)")

    log_path = log_dir / "pvalue_recalc.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "pvalue_recalc.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
