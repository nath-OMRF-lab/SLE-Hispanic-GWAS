#!/usr/bin/env python
"""Subset each of a target's datasets down to the resolved analysis SNP
set, keeping all canonical columns. Analysis-track counterpart of
subset_axis_snps.py.

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/subset_analysis_snps.py --target genomewide_common_maf05

Reads:  results/<target>/analysis_snps/analysis_snps.txt
Writes: results/<target>/analysis_snp_subset/<dataset>.tsv   (one per dataset)
        results/<target>/logs/analysis_snp_subset.log
        results/<target>/done/analysis_snp_subset.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402
from scripts.lib.gwas_io import read_gwas_summary  # noqa: E402

CANONICAL_COLUMNS = (
    "snp_id",
    "chr",
    "pos",
    "effect_allele",
    "other_allele",
    "eaf",
    "beta",
    "se",
    "pval",
    "n",
)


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

    analysis_snps_path = target["output_dir"] / "analysis_snps" / "analysis_snps.txt"
    if not analysis_snps_path.is_file():
        raise ConfigError(
            f"expected analysis SNP set not found: {analysis_snps_path} (run analysis_snps first)"
        )
    analysis_ids = {
        line.strip()
        for line in analysis_snps_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }

    out_dir = target["output_dir"] / "analysis_snp_subset"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"analysis SNP set size: {len(analysis_ids)}")

    for dset_name in target["datasets"]:
        dataset = cfg["datasets"][dset_name]
        df = read_gwas_summary(dataset["path"], dataset["columns"])
        sub = df[df["snp_id"].isin(analysis_ids)]
        out_path = out_dir / f"{dset_name}.tsv"
        sub[list(CANONICAL_COLUMNS)].to_csv(out_path, sep="\t", index=False)
        log(f"  {dset_name}: {len(sub)} rows -> {out_path}")

    log_path = log_dir / "analysis_snp_subset.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "analysis_snp_subset.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
