#!/usr/bin/env python
"""Format each dataset's EAF-filled axis-SNP subset into MR-MEGA's expected
per-study input format (MARKERNAME EA NEA EAF BETA SE CHROMOSOME POSITION N)
and write the filelist MR-MEGA's -i option expects. This is the axis-SNP
version of the input files, used to compute MR-MEGA's ancestry axes (MDS).

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/prepare_mrmega_axis_input.py --target genomewide_common_maf05

Reads:  results/<target>/eaf_filled/<dataset>.tsv
Writes: results/<target>/axis_mrmega_input/<dataset>.txt   (one per dataset)
        results/<target>/axis_mrmega_input/filelist.txt
        results/<target>/logs/axis_mrmega_input.log
        results/<target>/done/axis_mrmega_input.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402

MRMEGA_COLUMN_RENAME = {
    "snp_id": "MARKERNAME",
    "effect_allele": "EA",
    "other_allele": "NEA",
    "eaf": "EAF",
    "beta": "BETA",
    "se": "SE",
    "chr": "CHROMOSOME",
    "pos": "POSITION",
}
MRMEGA_OUTPUT_COLUMNS = [
    "MARKERNAME", "EA", "NEA", "EAF", "BETA", "SE", "CHROMOSOME", "POSITION", "N",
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

    in_dir = target["output_dir"] / "eaf_filled"
    out_dir = target["output_dir"] / "axis_mrmega_input"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")

    filelist_paths = []
    for dset_name in target["datasets"]:
        dataset = cfg["datasets"][dset_name]
        in_path = in_dir / f"{dset_name}.tsv"
        if not in_path.is_file():
            raise ConfigError(f"expected {in_path} not found (run eaf_filled first)")
        df = pd.read_csv(in_path, sep="\t", dtype={"snp_id": str, "chr": str})

        df = df.dropna(subset=["snp_id", "effect_allele", "other_allele", "beta", "se"])
        if cfg["sample_size_mode"] == "effective_n":
            # Neff is a per-study scalar, not a per-SNP quantity - override
            # whatever N the file provides (usually just n_total repeated).
            df["n"] = dataset["sample_size"]
        else:
            df["n"] = df["n"].fillna(dataset["sample_size"])
        df = df.rename(columns=MRMEGA_COLUMN_RENAME).rename(columns={"n": "N"})

        out_path = out_dir / f"{dset_name}.txt"
        df[MRMEGA_OUTPUT_COLUMNS].to_csv(out_path, sep="\t", index=False, na_rep="NA")
        log(f"  {dset_name}: {len(df)} rows -> {out_path}")
        filelist_paths.append(str(out_path))

    filelist_path = out_dir / "filelist.txt"
    filelist_path.write_text("\n".join(filelist_paths) + "\n", encoding="utf-8")
    log(f"wrote {filelist_path}")

    log_path = log_dir / "axis_mrmega_input.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "axis_mrmega_input.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
