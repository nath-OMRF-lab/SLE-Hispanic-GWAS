#!/usr/bin/env python
"""Run MR-MEGA's actual trans-ethnic meta-regression on the analysis SNP
set, using the ancestry axes already computed by mds_axes (--precalculated),
producing the pipeline's final output: p_association, p_ancestry_het,
p_residual_het (MR-MEGA's own column names: P-value_association,
P-value_ancestry_het, P-value_residual_het - left as-is, not relabeled).

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/run_mrmega.py --target genomewide_common_maf05

Reads:  results/<target>/analysis_mrmega_input/filelist.txt
Writes: results/<target>/mrmega/mrmega.result
        results/<target>/logs/mrmega.log
        results/<target>/done/mrmega.done
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402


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

    filelist_path = target["output_dir"] / "analysis_mrmega_input" / "filelist.txt"
    if not filelist_path.is_file():
        raise ConfigError(
            f"expected {filelist_path} not found (run analysis_mrmega_input first)"
        )

    out_dir = target["output_dir"] / "mrmega"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    mrmega = str(cfg["software"]["bin"]["mrmega"])
    pc_count = target["pc_count"]
    out_prefix = out_dir / "mrmega"
    cmd = [
        mrmega,
        "--qt",
        "-i", str(filelist_path),
        "-o", str(out_prefix),
        "--pc", str(pc_count),
        "--precalculated",
    ]

    print(f"target: {args.target}")
    print(f"running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    log_path = log_dir / "mrmega.log"
    log_path.write_text(
        f"command: {' '.join(cmd)}\n\n--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}\n",
        encoding="utf-8",
    )
    print(result.stdout)
    if result.stderr:
        print(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"mrmega failed (exit {result.returncode}); see {log_path}")

    result_path = Path(f"{out_prefix}.result")
    if not result_path.is_file():
        raise RuntimeError(f"mrmega reported success but {result_path} was not created")
    print(f"wrote {result_path}")

    done_path = done_dir / "mrmega.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
