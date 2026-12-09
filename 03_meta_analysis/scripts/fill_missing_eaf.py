#!/usr/bin/env python
"""Fill in missing EAF values from a dataset's declared population reference
panel, for datasets opted in via `eaf_from_ref_panel: true` in data.yaml.

The panel reports allele frequency for its own A1 allele, which may or may
not be the dataset's effect_allele - so every fill is matched against the
dataset's own effect_allele/other_allele before use, so the filled-in EAF
always reflects the same allele the dataset's beta/SE are measured against:

    effect_allele == panel A1, other_allele == panel A2  ->  eaf = MAF (freq of A1)
    effect_allele == panel A2, other_allele == panel A1  ->  eaf = 1 - MAF
    anything else (allele mismatch, e.g. indel coding or a genuine strand
    difference)                                           ->  left missing

This runs after axis_harmonize, which already reconciled each dataset's
effect_allele/other_allele (including strand flips) against the same
reference panel - so by this point every dataset's alleles are already on a
consistent orientation and this step only needs the simple direct/swap
check (no complement/strand-flip case can occur here anymore, since
axis_harmonize either already resolved it or dropped the SNP as
ambiguous/mismatched).

Datasets not opted in (eaf_from_ref_panel: false) are passed through
unchanged.

Standalone CLI script - runnable and testable by hand, e.g.:

    python scripts/fill_missing_eaf.py --target genomewide_common_maf05

Reads:  results/<target>/axis_harmonized/<dataset>.tsv
Writes: results/<target>/eaf_filled/<dataset>.tsv   (one per dataset)
        results/<target>/logs/eaf_filled.log
        results/<target>/done/eaf_filled.done
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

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


def _run_plink_freq(plink: str, panel_prefix: Path, extract_path: Path, out_prefix: Path) -> Path:
    cmd = [
        plink,
        "--bfile", str(panel_prefix),
        "--allow-extra-chr",
        "--extract", str(extract_path),
        "--freq",
        "--out", str(out_prefix),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"plink --freq failed (exit {result.returncode}) for {panel_prefix}:\n{result.stdout}\n{result.stderr}"
        )
    return Path(f"{out_prefix}.frq")


def _read_frq(frq_path: Path) -> dict[str, tuple[str, str, float]]:
    panel = {}
    with frq_path.open(encoding="utf-8") as fh:
        header = fh.readline().split()
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            fields = line.split()
            snp = fields[idx["SNP"]]
            a1 = fields[idx["A1"]]
            a2 = fields[idx["A2"]]
            maf = fields[idx["MAF"]]
            if maf == "NA":
                continue
            panel[snp] = (a1, a2, float(maf))
    return panel


def main() -> None:
    args = parse_args()
    cfg = load_config(args.config_dir)

    if args.target not in cfg["targets"]:
        raise ConfigError(f"unknown target '{args.target}' (known: {list(cfg['targets'])})")
    target = cfg["targets"][args.target]

    in_dir = target["output_dir"] / "axis_harmonized"
    out_dir = target["output_dir"] / "eaf_filled"
    done_dir = target["output_dir"] / "done"
    log_dir = target["output_dir"] / "logs"
    for d in (out_dir, done_dir, log_dir):
        d.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg)
        log_lines.append(msg)

    log(f"target: {args.target}")
    plink = str(cfg["software"]["bin"]["plink"])

    for dset_name in target["datasets"]:
        dataset = cfg["datasets"][dset_name]
        in_path = in_dir / f"{dset_name}.tsv"
        if not in_path.is_file():
            raise ConfigError(f"expected {in_path} not found (run axis_harmonize first)")
        df = pd.read_csv(in_path, sep="\t", dtype={"snp_id": str, "chr": str})

        out_path = out_dir / f"{dset_name}.tsv"

        if not dataset["eaf_from_ref_panel"]:
            df.to_csv(out_path, sep="\t", index=False)
            log(f"  {dset_name}: eaf_from_ref_panel=false, passthrough ({len(df)} rows)")
            continue

        missing_mask = df["eaf"].isna()
        n_missing = int(missing_mask.sum())
        log(
            f"  {dset_name}: {len(df)} rows, {n_missing} missing EAF, "
            f"filling from '{dataset['ref_panel_population']}' panel"
        )

        if n_missing == 0:
            df.to_csv(out_path, sep="\t", index=False)
            continue

        panel_prefix = cfg["population_panels"][dataset["ref_panel_population"]]
        extract_path = out_dir / f"{dset_name}_missing_snps.txt"
        extract_path.write_text(
            "\n".join(df.loc[missing_mask, "snp_id"]) + "\n", encoding="utf-8"
        )
        freq_prefix = out_dir / f"{dset_name}_plink_freq"
        frq_path = _run_plink_freq(plink, panel_prefix, extract_path, freq_prefix)
        panel_freqs = _read_frq(frq_path)

        filled = 0
        mismatched = 0
        not_in_panel = 0
        for idx in df.index[missing_mask]:
            snp_id = df.at[idx, "snp_id"]
            entry = panel_freqs.get(snp_id)
            if entry is None:
                not_in_panel += 1
                continue
            a1, a2, maf = entry
            ea = df.at[idx, "effect_allele"]
            nea = df.at[idx, "other_allele"]
            if ea == a1 and nea == a2:
                df.at[idx, "eaf"] = maf
                filled += 1
            elif ea == a2 and nea == a1:
                df.at[idx, "eaf"] = 1 - maf
                filled += 1
            else:
                mismatched += 1

        log(
            f"    filled: {filled}, allele mismatch: {mismatched}, "
            f"not in panel: {not_in_panel}"
        )
        df.to_csv(out_path, sep="\t", index=False)

    log_path = log_dir / "eaf_filled.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    done_path = done_dir / "eaf_filled.done"
    done_path.write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
