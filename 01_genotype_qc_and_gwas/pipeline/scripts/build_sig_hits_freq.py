#!/usr/bin/env python
"""
scripts/build_sig_hits_freq.py

Stage 8d: for SNPs with GWAS P below a threshold, report the effect allele's
frequency in cases and controls (from `plink --freq case-control` on the
same qc_final fileset the GWAS ran on) alongside the association stats.
Joined on SNP (both files come from the same qc_final .bim, so SNP naming
and the A1/effect-allele choice are guaranteed consistent -- no allele
flipping needed).

Example:
    python scripts/build_sig_hits_freq.py \
        --gwas-tsv results/gwas/Yuc_topmed_imputed_3pc.tsv \
        --frq-cc results/gwas/Yuc_topmed_imputed_3pc.freq.frq.cc \
        --max-pvalue 0.05 \
        --out-tsv results/gwas/Yuc_topmed_imputed_3pc.sig_hits_with_freq.tsv
"""
import argparse
import bisect
import logging

import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

OUT_COLUMNS = [
    "CHR", "SNP", "BP", "GENE", "A1", "A2", "BETA", "SE", "P",
    "CASE_EFFECT_ALLELE_FREQ", "CONTROL_EFFECT_ALLELE_FREQ",
    "N_CASE_ALLELES", "N_CONTROL_ALLELES",
]

# Safety bound for the nearest-gene backward scan, generously larger than any
# real gene span (largest human genes, e.g. DMD, are ~2.4Mb) so it never
# under-scans, without degrading to a full-chromosome scan per SNP.
MAX_GENE_SPAN = 5_000_000


def load_gene_index(path):
    """MAGMA-style gene location file (entrez_id, chr, start, stop, strand,
    symbol) -> {chrom: (starts, stops, symbols) sorted by START}, one per
    chromosome, for a bisect-based overlap/nearest-gene lookup."""
    genes = pd.read_csv(
        path, sep=r"\s+", header=None,
        names=["entrez_id", "CHR", "START", "STOP", "STRAND", "SYMBOL"],
        dtype={"CHR": str},
    )
    genes["CHR"] = genes["CHR"].str.replace(r"^chr", "", regex=True)
    index = {}
    for chrom, grp in genes.groupby("CHR"):
        grp = grp.sort_values("START").reset_index(drop=True)
        index[chrom] = (grp["START"].tolist(), grp["STOP"].tolist(), grp["SYMBOL"].tolist())
    return index


def annotate_gene(chrom, pos, gene_index):
    """Gene symbol(s) overlapping (chrom, pos), or the nearest gene with its
    distance if pos falls in an intergenic region. Empty string if the
    chromosome has no genes in the annotation file."""
    entry = gene_index.get(str(chrom))
    if entry is None:
        return ""
    starts, stops, symbols = entry
    i = bisect.bisect_right(starts, pos)

    overlapping = []
    j = i - 1
    while j >= 0 and pos - starts[j] < MAX_GENE_SPAN:
        if starts[j] <= pos <= stops[j]:
            overlapping.append(symbols[j])
        j -= 1
    if overlapping:
        return ";".join(sorted(set(overlapping)))

    best_symbol, best_dist = None, None
    for k in (i - 1, i):
        if 0 <= k < len(starts):
            dist = 0 if starts[k] <= pos <= stops[k] else min(abs(pos - starts[k]), abs(pos - stops[k]))
            if best_dist is None or dist < best_dist:
                best_dist, best_symbol = dist, symbols[k]
    if best_symbol is None:
        return ""
    return f"{best_symbol} (nearest, {best_dist}bp)"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gwas-tsv", required=True, help="format_gwas.py output (results/gwas/<dataset>.tsv)")
    p.add_argument("--frq-cc", required=True, help="plink --freq case-control output (.frq.cc)")
    p.add_argument("--gene-loc", required=True, help="MAGMA-style gene location file (resources/NCBI37.3.gene.loc)")
    p.add_argument("--max-pvalue", type=float, required=True, help="Keep rows with P < this")
    p.add_argument("--out-tsv", required=True)
    return p.parse_args()


def main():
    args = parse_args()

    gwas = pd.read_csv(args.gwas_tsv, sep="\t")
    sig = gwas[gwas["P"].notna() & (gwas["P"] < args.max_pvalue)].copy()
    logger.info(
        "build_sig_hits_freq: %d/%d SNPs with P < %s", len(sig), len(gwas), args.max_pvalue
    )

    frq = pd.read_csv(args.frq_cc, sep=r"\s+")
    frq = frq.rename(columns={
        "MAF_A": "CASE_EFFECT_ALLELE_FREQ",
        "MAF_U": "CONTROL_EFFECT_ALLELE_FREQ",
        "NCHROBS_A": "N_CASE_ALLELES",
        "NCHROBS_U": "N_CONTROL_ALLELES",
    })[["SNP", "A1", "CASE_EFFECT_ALLELE_FREQ", "CONTROL_EFFECT_ALLELE_FREQ", "N_CASE_ALLELES", "N_CONTROL_ALLELES"]]

    gene_index = load_gene_index(args.gene_loc)
    merged = sig.merge(frq, on="SNP", how="left", suffixes=("", "_frq"))
    merged["GENE"] = [annotate_gene(c, p, gene_index) for c, p in zip(merged["CHR"], merged["BP"])]
    logger.info("build_sig_hits_freq: annotated %d SNPs with gene names from %s", len(merged), args.gene_loc)

    # A1 (effect allele) comes from the same qc_final .bim on both sides, so
    # this should always match; flag (don't silently trust) if it doesn't.
    mismatched = merged["A1_frq"].notna() & (merged["A1"] != merged["A1_frq"])
    if mismatched.any():
        logger.warning(
            "build_sig_hits_freq: %d SNP(s) have a different A1 in %s than in %s -- "
            "frequency values for these rows describe a different allele than BETA/P",
            int(mismatched.sum()), args.frq_cc, args.gwas_tsv,
        )
    missing_freq = merged["CASE_EFFECT_ALLELE_FREQ"].isna()
    if missing_freq.any():
        logger.warning(
            "build_sig_hits_freq: %d SNP(s) had no matching row in %s (no frequency reported)",
            int(missing_freq.sum()), args.frq_cc,
        )

    out = merged[OUT_COLUMNS].sort_values(by=["P"], kind="mergesort").reset_index(drop=True)
    out.to_csv(args.out_tsv, sep="\t", index=False)
    logger.info("build_sig_hits_freq: wrote %d rows -> %s", len(out), args.out_tsv)


if __name__ == "__main__":
    main()
