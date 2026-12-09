#!/usr/bin/env python3
"""
Build a reference panel.tsv restricted to samples that are >threshold pure
for their own main ancestry, using the per-sample ancestry proportions from
an unsupervised ADMIXTURE run (ADMIXTURE_K4_summary.xlsx / Per_Sample_Proportions).

Output keeps the original panel.tsv's two-column format (sample, population)
so it drops in as first_step.panel_file for the existing
build_reference_sample_lists / subset_reference_panel rule chain unchanged.

Usage:
    python build_pure_reference_panel.py \
        --xlsx ADMIXTURE_K4_summary.xlsx \
        --purity-threshold 0.95 \
        --out combined.pure95.panel.tsv
"""
import argparse

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--sheet", default="Per_Sample_Proportions")
    ap.add_argument("--purity-threshold", type=float, default=0.95)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    df = pd.read_excel(args.xlsx, sheet_name=args.sheet)
    ref = df[df["SOURCE"] == "reference"].copy()

    ancestry_labels = [c for c in ["AFR", "AMR", "EAS", "EUR"] if c in ref.columns]
    ref["own_proportion"] = ref.apply(lambda row: row[row["GROUP"]] if row["GROUP"] in ancestry_labels else float("nan"), axis=1)

    pure = ref[ref["own_proportion"] > args.purity_threshold]

    out = pure[["IID", "Subpopulation"]].rename(columns={"IID": "sample", "Subpopulation": "population"})
    out = out.sort_values(["population", "sample"]).reset_index(drop=True)
    out.to_csv(args.out, sep="\t", index=False)

    print(f"Purity threshold: {args.purity_threshold}")
    print("Kept per population:")
    print(out["population"].value_counts().sort_index().to_string())
    print("Kept per main ancestry group:")
    print(pure.groupby("GROUP").size().to_string())
    print(f"Total kept: {len(out)} / {len(ref)}")
    print(f"Written: {args.out}")


if __name__ == "__main__":
    main()
