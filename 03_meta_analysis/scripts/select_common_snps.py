#!/usr/bin/env python
"""Select SNPs present (non-missing) in at least min_studies of a target's
datasets - "present" means reported with a non-missing snp_id/beta/se/pval,
regardless of significance. `common: true` in analysis.yaml means
min_studies = the target's full dataset count (present in ALL of them);
`common: {min_studies: N}` relaxes that to N.

Standalone CLI script - takes no snakemake object, so it's runnable and
testable by hand, e.g.:

    python scripts/select_common_snps.py --target genomewide_common_maf05

Writes:
    results/<target>/common_snps/common_snps.txt   (one snp_id per line)
    results/<target>/logs/common_snps.log
    results/<target>/done/common_snps.done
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

    common = target["filters"]["axis_snps"]["common"]
    if common is None:
        raise ConfigError(f"target '{args.target}' does not enable the common filter")
    min_studies = common["min_studies"]

    out_dir = target["output_dir"] / "common_snps"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"datasets: {target['datasets']}")
    log(f"common filter: present (non-missing) in >= {min_studies} of {len(target['datasets'])} datasets")

    presence: Counter = Counter()
    for dset_name in target["datasets"]:
        dataset = cfg["datasets"][dset_name]
        df = read_gwas_summary(dataset["path"], dataset["columns"])
        present = df.dropna(subset=["snp_id", "beta", "se", "pval"])
        ids = set(present["snp_id"])
        log(f"  {dset_name}: {len(df)} rows, {len(ids)} non-missing SNPs")
        presence.update(ids)

    common_ids = sorted(snp for snp, count in presence.items() if count >= min_studies)
    log(f"SNPs present in >= {min_studies} of {len(target['datasets'])} datasets: {len(common_ids)}")

    out_path = out_dir / "common_snps.txt"
    out_path.write_text("\n".join(common_ids) + "\n", encoding="utf-8")
    log(f"wrote {out_path}")

    log_path = log_dir / "common_snps.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "common_snps.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
