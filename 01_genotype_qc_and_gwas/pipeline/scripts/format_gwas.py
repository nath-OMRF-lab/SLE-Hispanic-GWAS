#!/usr/bin/env python
"""
scripts/format_gwas.py

Stage 8b: format the raw PLINK association output into a clean, sorted TSV.

Handles both engines run_gwas.py can produce (see rules/gwas.smk):

  PLINK1.9 --logistic/--linear output is whitespace-padded and only carries
  the effect allele (A1) -- this script pulls in the other allele (A2) from
  the final QC'd .bim file (--bim, required for this format).

  PLINK2 --glm output (detected by a leading "#CHROM" column) already
  carries REF/ALT/A1 per row, so A2 is derived directly (whichever of
  REF/ALT isn't A1) and --bim is not needed/used.

Both are reordered to lead with the fields analysts actually want (CHR, SNP,
BP, A1, A2, BETA, SE, ...), sorted by chromosome then position, and written
as a real tab-separated .tsv.

For the PLINK1.9 path, A2 is attached by row position, not by merging on
SNP: imputed data can have multiple variants sharing one chr:pos-based SNP
ID (multiallelic sites, or indels that share A1 too, e.g. A/AAAAT and
A/AAAATAAAT at the same position), so SNP/A1 aren't a reliable join key.
PLINK's --logistic output has exactly one row per input variant, in .bim
order, so pairing by row position is both correct and unambiguous.

Examples:
    python scripts/format_gwas.py \
        --assoc results/gwas/LAMR_3pc.assoc.logistic \
        --bim results/qc_final/LAMR_3pc.bim \
        --out-tsv results/gwas/LAMR_3pc.tsv

    python scripts/format_gwas.py \
        --assoc results/gwas/Yuc_topmed_imputed_3pc.assoc.logistic \
        --out-tsv results/gwas/Yuc_topmed_imputed_3pc.tsv
"""
import argparse
import logging
import os

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

LEAD_COLUMNS = ["CHR", "SNP", "BP", "A1", "A2"]
# Columns that must hold a real number if present in the assoc file. A row
# where any of these can't be parsed (PLINK's "NA" for a non-converging
# test, a truncated line, etc.) is dropped and logged rather than silently
# sorted/written as garbage.
NUMERIC_COLUMNS = {"CHR", "BP", "NMISS", "BETA", "OR", "SE", "L95", "U95", "STAT", "P"}


def _drop_non_numeric(merged, out_tsv):
    """Coerce NUMERIC_COLUMNS to numeric; drop and log rows where any fail."""
    present = [c for c in merged.columns if c in NUMERIC_COLUMNS]
    original = merged[present]
    coerced = original.apply(pd.to_numeric, errors="coerce")
    # A cell is "bad" if it's non-numeric/unparseable (to_numeric -> NaN) OR
    # was already missing/blank in the source -- either way it's not usable.
    bad_cells = coerced.isna()
    bad_mask = bad_cells.any(axis=1)

    n_bad = int(bad_mask.sum())
    if n_bad:
        log_path = os.path.splitext(out_tsv)[0] + ".dropped_nonnumeric.log"
        bad_rows = merged.loc[bad_mask].copy()
        bad_cols = bad_cells.loc[bad_mask].apply(lambda r: ",".join(r.index[r]), axis=1)
        bad_rows.insert(0, "bad_columns", bad_cols)
        bad_rows.to_csv(log_path, sep="\t", index=False)
        logger.warning(
            "format_gwas: dropped %d row(s) with non-numeric/missing values in %s -> %s",
            n_bad, sorted(present), log_path,
        )

    merged[present] = coerced
    return merged.loc[~bad_mask].copy()


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--assoc", required=True, help="PLINK .assoc.logistic/.assoc.linear file (either engine)")
    p.add_argument(
        "--bim", default=None,
        help="Final QC'd .bim file (source of the A2/other allele); required only for PLINK1.9-style --assoc input",
    )
    p.add_argument("--out-tsv", required=True, help="Output sorted, tab-separated results file")
    return p.parse_args()


def _normalize_plink2(assoc):
    assoc = assoc.rename(columns={"#CHROM": "CHR", "POS": "BP", "ID": "SNP"})
    assoc["A2"] = np.where(assoc["A1"] == assoc["ALT"], assoc["REF"], assoc["ALT"])
    return assoc


def _normalize_plink1(assoc, bim_path):
    bim = pd.read_csv(bim_path, sep=r"\s+", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"])

    if len(assoc) != len(bim):
        raise ValueError(
            f"format_gwas: row count mismatch, assoc has {len(assoc)} rows but bim has {len(bim)} "
            f"(expected one .assoc row per .bim variant, in the same order)"
        )
    mismatched = (assoc["SNP"].to_numpy() != bim["SNP"].to_numpy()) | (assoc["BP"].to_numpy() != bim["BP"].to_numpy())
    if mismatched.any():
        raise ValueError(
            f"format_gwas: {mismatched.sum()} rows have SNP/BP mismatched between the assoc file and {bim_path} "
            f"at the same row position; cannot pair A2 by position"
        )

    assoc = assoc.copy()
    assoc["A2"] = bim["A2"].to_numpy()
    return assoc


def main():
    args = parse_args()

    assoc = pd.read_csv(args.assoc, sep=r"\s+")
    n_in = len(assoc)
    logger.info("format_gwas: %d rows loaded from %s", n_in, args.assoc)

    if "#CHROM" in assoc.columns:
        merged = _normalize_plink2(assoc)
    else:
        if not args.bim:
            raise SystemExit("format_gwas: --bim is required for PLINK1.9-style .assoc input")
        merged = _normalize_plink1(assoc, args.bim)

    other_columns = [c for c in merged.columns if c not in LEAD_COLUMNS]
    merged = merged[LEAD_COLUMNS + other_columns]

    merged = _drop_non_numeric(merged, args.out_tsv)

    merged = merged.sort_values(by=["CHR", "BP"], kind="mergesort").reset_index(drop=True)

    merged.to_csv(args.out_tsv, sep="\t", index=False)
    logger.info(
        "format_gwas: %d rows (of %d) -> %s (sorted by CHR, BP)", len(merged), n_in, args.out_tsv
    )


if __name__ == "__main__":
    main()
