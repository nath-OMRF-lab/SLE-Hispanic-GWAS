#!/usr/bin/env python
"""Reformat a target's meta-analysis result (MR-MEGA or METAL) into a
LocusZoom-ready association file -- mrmegask's counterpart of
gwassnakemake's scripts/format_locuszoom.py (same output convention).

Per the LocusZoom / LocalZoom upload requirements:
  - tab-delimited, sorted by chromosome then position
  - chromosome/position/ref_allele/alt_allele as individual columns
    (preferred over a combined "chrom_pos:ref/alt" marker column)
  - a p-value column
  - optional beta/stderr, oriented to the ALT allele as the effect allele

Reads the full `pvalue_recalc*/<method>.recalculated.result` file (not the
`*.simple.tsv.gz` derivative Manhattan-plotting uses) because only the full
file carries MarkerName -- the simple export drops it. Effect allele maps to
alt_allele, other allele to ref_allele (same convention as gwassnakemake's
own format_locuszoom.py; these are the pipeline's own allele-coding
columns, not necessarily the reference-genome strand, but used consistently
across every row, which is all LocusZoom needs).

Out-of-bounds SNPs (chr:pos outside GRCh37's real chromosome boundaries)
are NOT re-filtered here -- they're already excluded upstream, at the
harmonize (QC) step (see scripts/lib/harmonize.py / genome_build.py), so
every downstream file, this one included, is consistent by construction.

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/format_locuszoom.py --target my_target --method metal
    python scripts/format_locuszoom.py --target my_target --method mrmega

Reads:  results/<target>/pvalue_recalc_metal/metal.recalculated.result    (method=metal)
        results/<target>/pvalue_recalc/mrmega.recalculated.result        (method=mrmega)
Writes: results/<target>/locuszoom/<method>.locuszoom.tsv
        results/<target>/logs/locuszoom_<method>.log
        results/<target>/done/locuszoom_<method>.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402

METHOD_INPUT = {
    "metal": ("pvalue_recalc_metal", "metal.recalculated.result"),
    "mrmega": ("pvalue_recalc", "mrmega.recalculated.result"),
}
METHOD_DONE_DEP = {"metal": "pvalue_recalc_metal", "mrmega": "pvalue_recalc"}
METHOD_COLUMN_MAP = {
    "metal": {
        "Chromosome": "chromosome", "Position": "position",
        "Allele2": "ref_allele", "Allele1": "alt_allele",
        "MarkerName": "variant_id", "P-value": "pvalue",
        "Effect": "beta", "StdErr": "stderr",
    },
    "mrmega": {
        "Chromosome": "chromosome", "Position": "position",
        "NEA": "ref_allele", "EA": "alt_allele",
        "MarkerName": "variant_id", "P-value_association": "pvalue",
        "beta_0": "beta", "se_0": "stderr",
    },
}
OUT_COLUMNS = ["chromosome", "position", "ref_allele", "alt_allele", "variant_id", "pvalue", "beta", "stderr"]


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
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--target", required=True, help="target name from analysis.yaml")
    parser.add_argument("--method", required=True, choices=("mrmega", "metal"))
    parser.add_argument("--config-dir", default="config", help="directory containing the 3 config yaml files")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cfg = load_config(args.config_dir)

    if args.target not in cfg["targets"]:
        raise ConfigError(f"unknown target '{args.target}' (known: {list(cfg['targets'])})")
    target = cfg["targets"][args.target]

    in_subdir, in_filename = METHOD_INPUT[args.method]
    in_path = target["output_dir"] / in_subdir / in_filename
    if not in_path.is_file():
        raise ConfigError(f"expected {in_path} not found (run the {METHOD_DONE_DEP[args.method]} step first)")

    out_dir = target["output_dir"] / "locuszoom"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}, method: {args.method}")
    log(f"reading {in_path}")
    df = pd.read_csv(in_path, sep="\t")
    n_in = len(df)
    log(f"{n_in} rows loaded")

    column_map = METHOD_COLUMN_MAP[args.method]
    missing = [c for c in column_map if c not in df.columns]
    if missing:
        raise ConfigError(f"{in_path} is missing expected column(s): {missing}")
    df = df.rename(columns=column_map)[OUT_COLUMNS]

    valid = df["pvalue"].notna() & (df["pvalue"] > 0) & (df["pvalue"] <= 1)
    n_dropped = int((~valid).sum())
    if n_dropped:
        log(f"dropping {n_dropped} rows with missing/invalid pvalue")
    df = df.loc[valid]

    sort_key = _chrom_sort_key(df["chromosome"])
    df = (
        df.assign(_chr_sort=sort_key)
        .sort_values(by=["_chr_sort", "position"], kind="mergesort")
        .drop(columns="_chr_sort")
        .reset_index(drop=True)
    )

    out_path = out_dir / f"{args.method}.locuszoom.tsv"
    df.to_csv(out_path, sep="\t", index=False)
    log(f"wrote {len(df)} rows -> {out_path} (sorted by chromosome, position)")

    log_path = log_dir / f"locuszoom_{args.method}.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / f"locuszoom_{args.method}.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
