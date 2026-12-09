#!/usr/bin/env python
"""Harmonize each dataset's axis-SNP subset against the target's reference
panel (METAL-style 4-way direct/swap/flip/flip_swap check - see
scripts/lib/harmonize.py for the full rationale), so every dataset is on a
consistent strand/effect-allele convention before MR-MEGA sees it.

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/harmonize_axis_snps.py --target genomewide_common_maf05

Reads:  results/<target>/axis_snp_subset/<dataset>.tsv
Writes: results/<target>/axis_harmonized/<dataset>.tsv   (one per dataset)
        results/<target>/logs/axis_harmonize.log
        results/<target>/done/axis_harmonize.done
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from config.config_loader import ConfigError, load_config  # noqa: E402
from scripts.lib.harmonize import (  # noqa: E402
    ancestry_a1_freq,
    extract_panel_alleles,
    harmonize_to_panel,
    palindromic_ids,
)  # noqa: E402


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

    in_dir = target["output_dir"] / "axis_snp_subset"
    out_dir = target["output_dir"] / "axis_harmonized"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    log(f"reference panel: {target['reference_panel']}")
    log(f"drop_ambiguous: {target['drop_ambiguous']}")
    log(f"ambiguous_strand: {target['ambiguous_strand']} (maf_max {target['ambiguous_maf_max']}, "
        f"flip_rate_max {target['ambiguous_flip_rate_max']})")

    per_dataset = {}
    all_snp_ids: set[str] = set()
    for dset_name in target["datasets"]:
        in_path = in_dir / f"{dset_name}.tsv"
        if not in_path.is_file():
            raise ConfigError(f"expected {in_path} not found (run axis_snp_subset first)")
        df = pd.read_csv(in_path, sep="\t", dtype={"snp_id": str, "chr": str})
        per_dataset[dset_name] = df
        all_snp_ids.update(df["snp_id"])

    log(f"union of SNP IDs across {len(target['datasets'])} datasets: {len(all_snp_ids)}")
    snp_list_path = out_dir / "_all_snp_ids.txt"
    snp_list_path.write_text("\n".join(sorted(all_snp_ids)) + "\n", encoding="utf-8")

    plink = str(cfg["software"]["bin"]["plink"])
    panel_prefix = target["reference_panel"]
    bim_out_prefix = out_dir / "_panel_alleles"
    panel = extract_panel_alleles(plink, panel_prefix, snp_list_path, bim_out_prefix)
    panel = panel.drop_duplicates(subset="snp_id", keep=False)  # drop ambiguous duplicate rsIDs in the panel itself
    log(f"panel alleles resolved for {len(panel)} of {len(all_snp_ids)} SNPs")

    for dset_name in target["datasets"]:
        df = per_dataset[dset_name]
        a1_freq = None
        if target["ambiguous_strand"] == "resolve_eaf":
            pop = cfg["datasets"][dset_name]["ref_panel_population"]
            a1_freq = ancestry_a1_freq(plink, cfg["population_panels"][pop], palindromic_ids(df), panel,
                                       out_dir / f"_{dset_name}_{pop}_freq")
        harmonized, stats = harmonize_to_panel(
            df, panel, drop_ambiguous=target["drop_ambiguous"], ambiguous_mode=target["ambiguous_strand"],
            a1_freq=a1_freq, maf_max=target["ambiguous_maf_max"],
            flip_rate_max=target["ambiguous_flip_rate_max"],
        )
        out_path = out_dir / f"{dset_name}.tsv"
        harmonized.to_csv(out_path, sep="\t", index=False)
        log(
            f"  {dset_name}: {stats['total']} rows -> {stats['kept']} kept "
            f"(out_of_bounds_excluded={stats['out_of_bounds_excluded']}, "
            f"direct={stats['direct']}, swap={stats['swap']}, flip={stats['flip']}, "
            f"flip_swap={stats['flip_swap']}, not_in_panel_passthrough={stats['not_in_panel_passthrough']}, "
            f"ambiguous_excluded={stats['ambiguous_excluded']}, ambiguous_passthrough={stats['ambiguous_passthrough']}, "
            f"mismatch_excluded={stats['mismatch_excluded']}, "
            f"ambiguous_same_strand={stats['ambiguous_same_strand']}, "
            f"ambiguous_strand_flipped={stats['ambiguous_strand_flipped']}, "
            f"ambiguous_midfreq_excluded={stats['ambiguous_midfreq_excluded']}, "
            f"ambiguous_flip_rate={stats['ambiguous_flip_rate']})"
        )

    log_path = log_dir / "axis_harmonize.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "axis_harmonize.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
