#!/usr/bin/env python
"""Finalize the axis SNP set for a target by taking the output of the last
enabled filter in the chain: common -> assoc -> maf -> ld_prune (each
optional; whichever was enabled last wins, since each filter narrows the
set produced by the ones before it).

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/resolve_axis_snps.py --target genomewide_common_maf05

Writes: results/<target>/axis_snps/axis_snps.txt
        results/<target>/logs/axis_snps.log
        results/<target>/done/axis_snps.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402

# (filter key in filters.axis_snps, output folder, output filename)
CHAIN = [
    ("common", "common_snps", "common_snps.txt"),
    ("assoc", "assoc_snps", "assoc_snps.txt"),
    ("maf", "maf_filtered", "maf_filtered.txt"),
    ("ld_prune", "ld_pruned", "ld_pruned.txt"),
]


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
    axis_filters = target["filters"]["axis_snps"]

    enabled = [(folder, fname) for key, folder, fname in CHAIN if axis_filters.get(key)]
    if not enabled:
        raise ConfigError(
            f"target '{args.target}': no axis_snps filters enabled - "
            "at least 'common' or 'assoc' must be set to establish a starting SNP set"
        )
    src_folder, src_file = enabled[-1]
    src_path = target["output_dir"] / src_folder / src_file
    if not src_path.is_file():
        raise ConfigError(f"expected upstream SNP list not found: {src_path} (run that step first)")

    out_dir = target["output_dir"] / "axis_snps"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"axis_snps filter chain: {axis_filters}")
    log(f"last enabled step: {src_folder}/{src_file}")

    ids = [line.strip() for line in src_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    log(f"axis SNP set size: {len(ids)}")

    out_path = out_dir / "axis_snps.txt"
    out_path.write_text("\n".join(ids) + "\n", encoding="utf-8")
    log(f"wrote {out_path}")

    log_path = log_dir / "axis_snps.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "axis_snps.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
