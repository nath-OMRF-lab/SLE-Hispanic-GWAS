#!/usr/bin/env python
"""
scripts/build_qc_report.py

Stage 10: Excel QC/GWAS report. Pulls together every stage's *.summary.json,
this dataset's resolved analysis parameters (via config_loader), and the
final GWAS results, into one workbook with three sheets:

  1. QC_Report   - a step-by-step waterfall: how many SNPs/samples went in,
                   how many were removed, at every filtering stage.
  2. Parameters  - every threshold/setting used, grouped by stage.
  3. GWAS_Summary - run context (N SNPs/cases/controls, lambda/lambda1000)
                   plus a count of SNPs falling in each p-value band:
                   [5e-3, 1], [1e-5, 5e-3), [1e-8, 1e-5), and p < 1e-8.

Example:
    python scripts/build_qc_report.py \
        --dataset LAMR_3pc \
        --qc-snps-summary results/qc_snps/LAMR_3pc.summary.json \
        --qc-samples-summary results/qc_samples/LAMR_3pc.summary.json \
        --pruned-summary results/pruned/LAMR_3pc.summary.json \
        --relatedness-summary results/relatedness/LAMR_3pc.summary.json \
        --final-qc-summary results/qc_final/LAMR_3pc.summary.json \
        --gwas-tsv results/gwas/LAMR_3pc.tsv \
        --manhattan-stats results/manhattan/LAMR_3pc.stats.json \
        --out-xlsx results/report/LAMR_3pc.qc_gwas_report.xlsx
"""
import argparse
import json
import logging
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "config"))
from config_loader import load_config  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

# p-value band edges, ascending; the top edge is nudged past 1.0 so p==1.0 falls in the last band.
PVALUE_BINS = [0, 1e-8, 1e-5, 5e-3, 1.0000001]
PVALUE_LABELS = [
    "p < 1e-8 (genome-wide significant)",
    "1e-8 <= p < 1e-5 (suggestive)",
    "1e-5 <= p < 5e-3",
    "5e-3 <= p <= 1 (not significant)",
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", required=True, help="Dataset name (key in data.yaml)")
    p.add_argument("--qc-snps-summary", required=True)
    p.add_argument("--qc-samples-summary", required=True)
    p.add_argument("--pruned-summary", required=True)
    p.add_argument("--relatedness-summary", required=True)
    p.add_argument("--final-qc-summary", required=True)
    p.add_argument("--gwas-tsv", required=True)
    p.add_argument("--manhattan-stats", required=True)
    p.add_argument("--sig-hits-freq-tsv", required=True)
    p.add_argument("--out-xlsx", required=True)
    return p.parse_args()


def _load_json(path):
    with open(path) as fh:
        return json.load(fh)


def build_qc_report_rows(qc_snps, qc_samples, pruned, relatedness, final_qc):
    rows = []

    def add(step, kind, before, removed, after):
        rows.append({"Step": step, "Type": kind, "N_Before": before, "N_Removed": removed, "N_After": after})

    n_snps_raw = qc_snps["variants_in"]
    n_samples_raw = qc_samples["samples_in"]  # SNP QC never touches samples, so this equals the raw sample count.
    add("Raw input", "SNPs", None, None, n_snps_raw)
    add("Raw input", "Samples", None, None, n_samples_raw)

    running = n_snps_raw
    if qc_snps["variants_removed_autosomal_filter"]:
        after = running - qc_snps["variants_removed_autosomal_filter"]
        add("Autosomal filter (chr 1-22)", "SNPs", running, qc_snps["variants_removed_autosomal_filter"], after)
        running = after
    after = running - qc_snps["variants_removed_missing"]
    add("SNP missingness filter (--geno)", "SNPs", running, qc_snps["variants_removed_missing"], after)
    running = after
    after = running - qc_snps["variants_removed_hwe"]
    add("HWE filter (--hwe)", "SNPs", running, qc_snps["variants_removed_hwe"], after)
    running = after
    after = running - qc_snps["variants_removed_maf"]
    add("MAF filter (--maf)", "SNPs", running, qc_snps["variants_removed_maf"], after)
    running = after
    assert running == qc_snps["variants_out"], "SNP QC waterfall doesn't reconcile with plink's reported output count"

    add(
        "Sample missingness filter (--mind)", "Samples",
        qc_samples["samples_in"], qc_samples["samples_removed_mind"], qc_samples["samples_out"],
    )

    add(
        "LD pruning (info only - variant list used for relatedness/PCA, not applied to the analysis set)", "SNPs",
        pruned["variants_in"], pruned["variants_in"] - pruned["variants_kept"], pruned["variants_kept"],
    )

    add(
        "Relatedness filter (--rel-cutoff)", "Samples",
        relatedness["samples_in"], relatedness["samples_removed_related"], relatedness["samples_kept"],
    )

    add("Final QC'd dataset", "SNPs", None, None, final_qc["variants"])
    add("Final QC'd dataset", "Samples", None, None, final_qc["samples_out"])
    add("Final QC'd dataset", "Cases", None, None, final_qc["n_cases"])
    add("Final QC'd dataset", "Controls", None, None, final_qc["n_controls"])

    return pd.DataFrame(rows)


def build_parameters_rows(dataset_analysis):
    rows = []
    for stage, params in dataset_analysis.items():
        if not isinstance(params, dict):
            continue
        for key, value in params.items():
            rows.append({"Stage": stage, "Parameter": key, "Value": value})
    return pd.DataFrame(rows)


def build_gwas_summary(gwas_tsv, manhattan_stats):
    gwas = pd.read_csv(gwas_tsv, sep="\t")
    gwas = gwas[gwas["P"].notna()]

    # PVALUE_BINS is ascending, so pd.cut assigns labels in the same order: bin i -> PVALUE_LABELS[i].
    band = pd.cut(gwas["P"], bins=PVALUE_BINS, labels=PVALUE_LABELS, right=False, include_lowest=True)
    counts = band.value_counts().reindex(PVALUE_LABELS)
    band_df = pd.DataFrame({
        "P_value_range": PVALUE_LABELS,
        "N_SNPs": counts.values,
        "Percent_of_tested_SNPs": (counts.values / len(gwas) * 100).round(3),
    })

    context_rows = [
        {"Metric": "Dataset", "Value": manhattan_stats["dataset"]},
        {"Metric": "SNPs tested", "Value": manhattan_stats["n_snps"]},
        {"Metric": "Cases", "Value": manhattan_stats["n_cases"]},
        {"Metric": "Controls", "Value": manhattan_stats["n_controls"]},
        {"Metric": "Genomic inflation factor (lambda)", "Value": round(manhattan_stats["lambda"], 4)},
        {"Metric": "Lambda1000", "Value": round(manhattan_stats["lambda1000"], 4)},
    ]
    context_df = pd.DataFrame(context_rows)

    return context_df, band_df


def main():
    args = parse_args()
    os.makedirs(os.path.dirname(args.out_xlsx), exist_ok=True)

    qc_snps = _load_json(args.qc_snps_summary)
    qc_samples = _load_json(args.qc_samples_summary)
    pruned = _load_json(args.pruned_summary)
    relatedness = _load_json(args.relatedness_summary)
    final_qc = _load_json(args.final_qc_summary)
    manhattan_stats = _load_json(args.manhattan_stats)
    sig_hits_df = pd.read_csv(args.sig_hits_freq_tsv, sep="\t")
    logger.info("Significant hits (with case/control AF): %d rows", len(sig_hits_df))

    qc_report_df = build_qc_report_rows(qc_snps, qc_samples, pruned, relatedness, final_qc)
    logger.info("QC report: %d waterfall rows", len(qc_report_df))

    cfg = load_config()
    dataset_analysis = cfg["data"]["datasets"][args.dataset]["analysis"]
    params_df = build_parameters_rows(dataset_analysis)
    logger.info("Parameters: %d rows across %d stages", len(params_df), params_df["Stage"].nunique())

    context_df, band_df = build_gwas_summary(args.gwas_tsv, manhattan_stats)
    logger.info("GWAS summary: %d SNPs binned into %d p-value ranges", int(band_df["N_SNPs"].sum()), len(band_df))

    with pd.ExcelWriter(args.out_xlsx, engine="openpyxl") as writer:
        qc_report_df.to_excel(writer, sheet_name="QC_Report", index=False)
        params_df.to_excel(writer, sheet_name="Parameters", index=False)
        context_df.to_excel(writer, sheet_name="GWAS_Summary", index=False, startrow=0, header=False)
        band_df.to_excel(writer, sheet_name="GWAS_Summary", index=False, startrow=len(context_df) + 2)
        sig_hits_df.to_excel(writer, sheet_name="Significant_Hits", index=False)

    logger.info("Wrote %s", args.out_xlsx)


if __name__ == "__main__":
    main()
