#!/usr/bin/env python
"""Resolve the analysis SNP set for a target - the SNPs actually
meta-analyzed by MR-MEGA. Independent of the axis_snps filter chain (built
straight from the raw datasets), per the target's `filters.analysis_snps`:

    min_studies_present: N   SNP present (non-missing beta/se/pval) in at
                              least N of the target's datasets
    restrict_to_assoc: {...} SNP reaches p < pvalue in at least min_studies
                              of the target's datasets

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/resolve_analysis_snps.py --target genomewide_common_maf05

Writes: results/<target>/analysis_snps/analysis_snps.txt
        results/<target>/logs/analysis_snps.log
        results/<target>/done/analysis_snps.done
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402
from scripts.lib.gwas_io import read_gwas_summary  # noqa: E402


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

    analysis_filter = target["filters"]["analysis_snps"]
    if analysis_filter is None:
        raise ConfigError(
            f"target '{args.target}': filters.analysis_snps is not set in analysis.yaml"
        )

    out_dir = target["output_dir"] / "analysis_snps"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"analysis_snps filter: {analysis_filter}")

    if analysis_filter["mode"] == "min_studies_present":
        min_studies = analysis_filter["min_studies_present"]
        presence = Counter()
        for dset_name in target["datasets"]:
            dataset = cfg["datasets"][dset_name]
            df = read_gwas_summary(dataset["path"], dataset["columns"])
            present = df.dropna(subset=["snp_id", "beta", "se", "pval"])
            ids = set(present["snp_id"])
            log(f"  {dset_name}: {len(ids)} non-missing SNPs")
            presence.update(ids)
        analysis_ids = sorted(snp for snp, count in presence.items() if count >= min_studies)
        log(f"SNPs present in >= {min_studies} of {len(target['datasets'])} datasets: {len(analysis_ids)}")

    elif analysis_filter["mode"] == "restrict_to_assoc":
        assoc = analysis_filter["restrict_to_assoc"]
        pvalue, min_studies = assoc["pvalue"], assoc["min_studies"]
        hits = Counter()
        for dset_name in target["datasets"]:
            dataset = cfg["datasets"][dset_name]
            df = read_gwas_summary(dataset["path"], dataset["columns"])
            sig = df[df["pval"] < pvalue].dropna(subset=["snp_id"])
            ids = set(sig["snp_id"])
            log(f"  {dset_name}: {len(ids)} SNPs with p < {pvalue}")
            hits.update(ids)
        analysis_ids = sorted(snp for snp, count in hits.items() if count >= min_studies)
        log(f"SNPs with p < {pvalue} in >= {min_studies} datasets: {len(analysis_ids)}")

    else:
        raise ConfigError(f"unknown analysis_snps mode: {analysis_filter['mode']}")

    out_path = out_dir / "analysis_snps.txt"
    out_path.write_text("\n".join(analysis_ids) + "\n", encoding="utf-8")
    log(f"wrote {out_path}")

    log_path = log_dir / "analysis_snps.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "analysis_snps.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
