#!/usr/bin/env python3
"""Aggregate every locus's SuSiEx output into one Excel workbook:
  Overview        -- one row per locus (window, populations, N, # credible sets)
  Credible_Sets   -- one row per (locus, credible set): length, purity, lead
                     SNP, and per-population REF/ALT/freq/beta/se/-log10p/
                     post-hoc probability (susiex.summary, split out of its
                     comma-joined per-population columns for readability)
  Credible_Set_SNPs -- one row per (locus, credible set, member SNP)
                     (susiex.cs -- can be >1 SNP per credible set)
"""
import argparse
import json

import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from gene_annotation import load_genes, nearest_gene, top_snp_across_populations

POP_LABELS = {"eas": "EAS", "eur": "EUR", "hisp": "AMR"}  # matches sorted(populations) order used by the pipeline


def _format_sheet(ws, n_rows, n_cols, header_color, col_width=16):
    header_fill = PatternFill("solid", fgColor=header_color)
    header_font = Font(bold=True, color="FFFFFF", size=11)
    alt_fill = PatternFill("solid", fgColor="D9E1F2")
    for c in range(1, n_cols + 1):
        cell = ws.cell(1, c)
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for r in range(2, n_rows + 2):
        if r % 2 == 0:
            for c in range(1, n_cols + 1):
                ws.cell(r, c).fill = alt_fill
    for c in range(1, n_cols + 1):
        ws.column_dimensions[get_column_letter(c)].width = col_width
    ws.freeze_panes = "A2"
    ws.row_dimensions[1].height = 30


def _split_pop_cols(series, n_pop, as_type=str):
    """'G,NA,G' -> [G, NA, G] per row, split into n_pop separate columns."""
    parts = series.astype(str).str.split(",", expand=True)
    parts = parts.reindex(columns=range(n_pop))
    if as_type is float:
        return [pd.to_numeric(parts[i].replace("NA", pd.NA), errors="coerce") for i in range(n_pop)]
    return [parts[i] for i in range(n_pop)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--loci", nargs="+", required=True)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--gene-annotation", required=True)
    ap.add_argument("--out-xlsx", required=True)
    args = ap.parse_args()

    PVALUE_THRESHOLD = 5e-8
    genes_df = load_genes(args.gene_annotation)

    overview_rows = []
    cs_rows = []
    snp_rows = []

    for locus in args.loci:
        locus_dir = f"{args.results_dir}/{locus}/susiex"
        diag_path = f"{locus_dir}/diagnostics.json"
        summary_path = f"{locus_dir}/susiex.summary"
        cs_path = f"{locus_dir}/susiex.cs"

        with open(diag_path, "r", encoding="utf-8") as fh:
            diag = json.load(fh)

        pops = diag["populations"]
        pop_labels = [POP_LABELS.get(p, p.upper()) for p in pops]
        n_pop = len(pops)

        # Per-population n_snps/min_P actually observed in this locus window
        # (from the extracted sumstats, independent of SuSiEx's fitted
        # credible sets) -- makes it obvious in the table, not just the
        # plot, when a "credible set" only reflects real signal in one
        # population and the others contributed noise.
        sig_flags = {}
        sumstats_by_pop = {}
        for pop_key, pop_lbl in POP_LABELS.items():
            sst_path = f"{args.results_dir}/{locus}/sumstats/{pop_key}.tsv"
            try:
                sst = pd.read_csv(sst_path, sep="\t")
            except FileNotFoundError:
                sst = pd.DataFrame(columns=["SNP", "CHR", "BP", "P"])
            sumstats_by_pop[pop_key] = sst
            min_p = pd.to_numeric(sst["P"], errors="coerce").min() if not sst.empty else pd.NA
            sig_flags[f"N_snps_{pop_lbl}"] = len(sst)
            sig_flags[f"MinP_{pop_lbl}"] = min_p
            sig_flags[f"GenomeWideSig_{pop_lbl}"] = bool(pd.notna(min_p) and min_p < PVALUE_THRESHOLD)

        top_snp, top_chr, top_bp, top_p, top_pop = top_snp_across_populations(sumstats_by_pop)
        gene_name, gene_dist = nearest_gene(genes_df, top_chr or diag["chr"], top_bp)

        overview_rows.append({
            "Locus": locus,
            "Chr": diag["chr"],
            "Start": diag["bp_start"],
            "End": diag["bp_end"],
            "Width_kb": round((diag["bp_end"] - diag["bp_start"]) / 1000, 1),
            "Populations": ", ".join(pop_labels),
            **{f"N_gwas_{lbl}": n for lbl, n in zip(pop_labels, diag["n_gwas"])},
            **sig_flags,
            "Top_SNP": top_snp,
            "Top_SNP_Population": POP_LABELS.get(top_pop, top_pop),
            "Top_SNP_BP": top_bp,
            "Top_SNP_P": top_p,
            "Nearest_Gene": gene_name,
            "Gene_Distance_bp": gene_dist,
            "N_credible_sets": diag.get("n_credible_sets", 0),
            "N_credible_set_snps": diag.get("n_credible_set_snps", 0),
        })

        try:
            summ = pd.read_csv(summary_path, sep="\t", comment="#")
        except (FileNotFoundError, pd.errors.EmptyDataError):
            summ = pd.DataFrame()

        if not summ.empty:
            ref = _split_pop_cols(summ["REF_ALLELE"], n_pop)
            alt = _split_pop_cols(summ["ALT_ALLELE"], n_pop)
            frq = _split_pop_cols(summ["REF_FRQ"], n_pop, as_type=float)
            beta = _split_pop_cols(summ["BETA"], n_pop, as_type=float)
            se = _split_pop_cols(summ["SE"], n_pop, as_type=float)
            neglog10p = _split_pop_cols(summ["-LOG10P"], n_pop, as_type=float)
            posthoc_cols = [c for c in summ.columns if c.startswith("POST-HOC_PROB_POP")]

            for i, row in summ.iterrows():
                rec = {
                    "Locus": locus,
                    "CS_ID": row["CS_ID"],
                    "CS_Length": row["CS_LENGTH"],
                    "CS_Purity": row["CS_PURITY"],
                    "Lead_SNP": row["MAX_PIP_SNP"],
                    "BP": row["BP"],
                    "MAX_PIP": row["MAX_PIP"],
                }
                for j, lbl in enumerate(pop_labels):
                    rec[f"REF_{lbl}"] = ref[j].iloc[i]
                    rec[f"ALT_{lbl}"] = alt[j].iloc[i]
                    rec[f"REF_FRQ_{lbl}"] = frq[j].iloc[i]
                    rec[f"BETA_{lbl}"] = beta[j].iloc[i]
                    rec[f"SE_{lbl}"] = se[j].iloc[i]
                    rec[f"NegLog10P_{lbl}"] = neglog10p[j].iloc[i]
                    if j < len(posthoc_cols):
                        rec[f"PostHocProb_{lbl}"] = pd.to_numeric(row[posthoc_cols[j]], errors="coerce")
                cs_rows.append(rec)

        try:
            cs_snps = pd.read_csv(cs_path, sep=r"\s+", engine="python")
        except (FileNotFoundError, pd.errors.EmptyDataError):
            cs_snps = pd.DataFrame()

        if not cs_snps.empty:
            for _, row in cs_snps.iterrows():
                snp_rows.append({
                    "Locus": locus,
                    "CS_ID": row["CS_ID"],
                    "SNP": row["SNP"],
                    "BP": row["BP"],
                    "CS_PIP": row.get("CS_PIP"),
                    "OVRL_PIP": row.get("OVRL_PIP"),
                })

    overview_df = pd.DataFrame(overview_rows)
    cs_df = pd.DataFrame(cs_rows)
    snp_df = pd.DataFrame(snp_rows)

    with pd.ExcelWriter(args.out_xlsx, engine="openpyxl") as writer:
        overview_df.to_excel(writer, sheet_name="Overview", index=False)
        _format_sheet(writer.sheets["Overview"], len(overview_df), max(len(overview_df.columns), 1),
                      "1F4E79", col_width=16)

        cs_df.to_excel(writer, sheet_name="Credible_Sets", index=False)
        _format_sheet(writer.sheets["Credible_Sets"], len(cs_df), max(len(cs_df.columns), 1),
                      "2E75B6", col_width=14)

        snp_df.to_excel(writer, sheet_name="Credible_Set_SNPs", index=False)
        _format_sheet(writer.sheets["Credible_Set_SNPs"], len(snp_df), max(len(snp_df.columns), 1),
                      "375623", col_width=16)

    print(f"[export_summary_table] {len(overview_df)} loci, {len(cs_df)} credible sets, "
          f"{len(snp_df)} credible-set SNPs -> {args.out_xlsx}")


if __name__ == "__main__":
    main()
