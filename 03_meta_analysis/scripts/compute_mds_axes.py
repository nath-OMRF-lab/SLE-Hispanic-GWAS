#!/usr/bin/env python
"""Compute MR-MEGA's ancestry axes (MDS) from the axis SNP set, using
mrmega.exe --print_pcs_and_die. That mode doesn't write a file - it prints
a table straight to stdout (one row per input file, PC0..PC{n-1} columns) -
so this script captures stdout, parses that table, and writes it out keyed
by dataset name (matching the axis_mrmega_input/<dataset>.txt filenames)
so downstream steps don't have to re-derive it.

MR-MEGA doesn't report eigenvalues, so "explained variance" isn't directly
available either. This script always asks mrmega for the maximum possible
number of axes (n_datasets - 1) - confirmed by hand that the leading axes'
values don't change based on how many are requested, since mrmega computes
the full eigendecomposition internally and only truncates the printed
output - then computes each axis's share of the total variance across all
of them, and uses that as an explained-variance proxy. Only the target's
configured `pc_count` leading axes are kept in axes.tsv (used downstream
for the regression); the full variance breakdown is saved separately so the
PCA plot can report accurate percentages.

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/compute_mds_axes.py --target genomewide_common_maf05

Reads:  results/<target>/axis_mrmega_input/filelist.txt
Writes: results/<target>/mds_axes/axes.tsv                (dataset, PC0..PC{pc_count-1})
        results/<target>/mds_axes/explained_variance.tsv  (axis, variance_ratio - all axes)
        results/<target>/logs/mds_axes.log                (full mrmega stdout/stderr)
        results/<target>/done/mds_axes.done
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


def _parse_pcs_table(stdout: str) -> tuple[list[str], list[tuple[str, list[float]]]]:
    lines = stdout.splitlines()
    header_idx = next((i for i, line in enumerate(lines) if line.startswith("PCs ")), None)
    if header_idx is None:
        raise RuntimeError("mrmega output did not contain a 'PCs ...' header line")

    pc_names = lines[header_idx].split()[1:]
    rows = []
    for line in lines[header_idx + 1:]:
        if not line.strip():
            break
        fields = line.split()
        file_path, values = fields[0], [float(v) for v in fields[1:]]
        rows.append((file_path, values))
    return pc_names, rows


def main() -> None:
    args = parse_args()
    cfg = load_config(args.config_dir)

    if args.target not in cfg["targets"]:
        raise ConfigError(f"unknown target '{args.target}' (known: {list(cfg['targets'])})")
    target = cfg["targets"][args.target]

    filelist_path = target["output_dir"] / "axis_mrmega_input" / "filelist.txt"
    if not filelist_path.is_file():
        raise ConfigError(
            f"expected {filelist_path} not found (run axis_mrmega_input first)"
        )

    out_dir = target["output_dir"] / "mds_axes"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    mrmega = str(cfg["software"]["bin"]["mrmega"])
    pc_count = target["pc_count"]
    max_pc = len(target["datasets"]) - 1
    out_prefix = out_dir / "mrmega_pcs"
    cmd = [
        mrmega,
        "--qt",
        "-i", str(filelist_path),
        "-o", str(out_prefix),
        "--pc", str(max_pc),
        "--print_pcs_and_die",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True)

    log_path = log_dir / "mds_axes.log"
    log_path.write_text(
        f"command: {' '.join(cmd)}\n\n--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}\n",
        encoding="utf-8",
    )

    if result.returncode != 0:
        raise RuntimeError(f"mrmega --print_pcs_and_die failed (exit {result.returncode}); see {log_path}")

    pc_names, rows = _parse_pcs_table(result.stdout)
    print(f"target: {args.target}")
    print(f"requested max axes: {max_pc}, keeping first {pc_count} for downstream use")
    print(f"PCs: {pc_names}")

    # Map each row's input file path back to its dataset name (axis_mrmega_input
    # writes files as <dataset>.txt, in target['datasets'] order).
    path_to_dataset = {
        str(out_dir.parent / "axis_mrmega_input" / f"{d}.txt"): d for d in target["datasets"]
    }
    named_rows = []
    for file_path, values in rows:
        dataset = path_to_dataset.get(file_path) or Path(file_path).stem
        named_rows.append((dataset, values))

    # Explained-variance proxy: each axis's share of the total variance across
    # all n_datasets-1 axes (mrmega doesn't report eigenvalues directly).
    n = len(named_rows)
    variance_ratios = []
    for i in range(len(pc_names)):
        col = [values[i] for _, values in named_rows]
        mean = sum(col) / n
        var = sum((v - mean) ** 2 for v in col) / n
        variance_ratios.append(var)
    total_var = sum(variance_ratios) or 1.0
    variance_ratios = [v / total_var for v in variance_ratios]

    variance_path = out_dir / "explained_variance.tsv"
    with variance_path.open("w", encoding="utf-8") as fh:
        fh.write("axis\tvariance_ratio\n")
        for pc_name, ratio in zip(pc_names, variance_ratios):
            fh.write(f"{pc_name}\t{ratio}\n")
            print(f"  {pc_name}: {ratio:.4f} of total variance")
    print(f"wrote {variance_path}")

    axes_path = out_dir / "axes.tsv"
    kept_pc_names = pc_names[:pc_count]
    with axes_path.open("w", encoding="utf-8") as fh:
        header = ["dataset"] + kept_pc_names
        fh.write("\t".join(header) + "\n")
        for dataset, values in named_rows:
            row = [dataset] + [str(v) for v in values[:pc_count]]
            fh.write("\t".join(row) + "\n")
            print(f"  {dataset}: {values[:pc_count]}")

    print(f"wrote {axes_path}")

    done_path = done_dir / "mds_axes.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
