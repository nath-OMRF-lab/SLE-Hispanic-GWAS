#!/usr/bin/env python
"""Run METAL's inverse-variance-weighted fixed-effect meta-analysis on the
exact same (harmonized) analysis SNP set used for MR-MEGA's final
association run - the per-study files in analysis_mrmega_input/ (already
formatted with MARKERNAME/EA/NEA/EAF/BETA/SE/CHROMOSOME/POSITION/N headers).

Writes and runs a METAL script (METAL's own command DSL - see
https://genome.sph.umich.edu/wiki/METAL_Documentation) with
SCHEME STDERR (uses our real BETA/SE, standard fixed-effect meta-analysis)
and ANALYZE HETEROGENEITY (adds Cochran's Q / I^2 heterogeneity columns).

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/run_metal.py --target genomewide_common_maf05

Reads:  results/<target>/analysis_mrmega_input/<dataset>.txt
Writes: results/<target>/metal/metal_output1.tbl
        results/<target>/metal/metal_script.txt
        results/<target>/logs/metal.log
        results/<target>/done/metal.done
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

    in_dir = target["output_dir"] / "analysis_mrmega_input"
    out_dir = target["output_dir"] / "metal"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    dataset_paths = []
    for dset_name in target["datasets"]:
        p = in_dir / f"{dset_name}.txt"
        if not p.is_file():
            raise ConfigError(f"expected {p} not found (run analysis_mrmega_input first)")
        dataset_paths.append(p)

    out_prefix = out_dir / "metal_output"
    script_lines = [
        "SEPARATOR TAB",
        "MARKERLABEL MARKERNAME",
        "ALLELELABELS EA NEA",
        "EFFECTLABEL BETA",
        "STDERRLABEL SE",
        "FREQLABEL EAF",
        "AVERAGEFREQ ON",
        "MINMAXFREQ ON",
        "TRACKPOSITIONS ON",
        "CHROMOSOMELABEL CHROMOSOME",
        "POSITIONLABEL POSITION",
        "SCHEME STDERR",
        "GENOMICCONTROL OFF",
        "MAXWARNINGS 999999",
        f"OUTFILE {out_prefix} .tbl",
        "",
    ]
    for p in dataset_paths:
        script_lines.append(f"PROCESS {p}")
    script_lines += ["", "ANALYZE HETEROGENEITY", "", "QUIT", ""]

    script_path = out_dir / "metal_script.txt"
    script_path.write_text("\n".join(script_lines), encoding="utf-8")

    metal = str(cfg["software"]["bin"]["metal"])
    cmd = [metal, str(script_path)]

    print(f"target: {args.target}")
    print(f"running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    log_path = log_dir / "metal.log"
    log_path.write_text(
        f"command: {' '.join(cmd)}\n\n--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}\n",
        encoding="utf-8",
    )
    print(result.stdout)
    if result.stderr:
        print(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"metal failed (exit {result.returncode}); see {log_path}")

    result_path = Path(f"{out_prefix}1.tbl")
    if not result_path.is_file():
        raise RuntimeError(f"metal reported success but {result_path} was not created")
    print(f"wrote {result_path}")

    done_path = done_dir / "metal.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
