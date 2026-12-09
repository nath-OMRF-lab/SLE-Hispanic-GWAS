"""Shared nearest-gene lookup against inputs/gene_annotation.gtf.tsv
(columns: chr, start, end, feature_type, gene_name, gene_type, strand --
a flattened GENCODE GTF). Used by both plot_locus_report.py (plot title)
and export_summary_table.py (Excel Overview sheet).
"""
import numpy as np
import pandas as pd


def load_genes(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype={"chr": str}, usecols=["chr", "start", "end", "feature_type", "gene_name"])
    df = df[df["feature_type"] == "gene"].copy()
    df["chr"] = df["chr"].str.replace("chr", "", regex=False).str.strip()
    return df.reset_index(drop=True)


def nearest_gene(genes_df: pd.DataFrame, chrom, pos):
    """Return (gene_name, distance_bp) to the nearest gene, or ("", None)."""
    if genes_df.empty or pos is None or pd.isna(pos):
        return ("", None)
    chrom = str(chrom).replace("chr", "").strip()
    sub = genes_df[genes_df["chr"] == chrom]
    if sub.empty:
        return ("", None)
    start = sub["start"].to_numpy()
    end = sub["end"].to_numpy()
    pos = float(pos)
    dist = np.where(pos < start, start - pos, np.where(pos > end, pos - end, 0))
    idx = int(np.argmin(dist))
    return (str(sub["gene_name"].iloc[idx]), int(dist[idx]))


def top_snp_across_populations(sumstats_by_pop: dict):
    """sumstats_by_pop: {pop_name: DataFrame with SNP/CHR/BP/P columns}.
    Returns (snp, chrom, bp, p, pop) for the single lowest P-value across
    all populations, or (None, None, None, None, None) if all are empty.
    """
    best = None
    for pop, df in sumstats_by_pop.items():
        if df.empty:
            continue
        p = pd.to_numeric(df["P"], errors="coerce")
        idx = p.idxmin()
        if pd.isna(p.loc[idx]):
            continue
        row = df.loc[idx]
        if best is None or p.loc[idx] < best[3]:
            best = (row["SNP"], row["CHR"], int(row["BP"]), float(p.loc[idx]), pop)
    return best if best is not None else (None, None, None, None, None)
