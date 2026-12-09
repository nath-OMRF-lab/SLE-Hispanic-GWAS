"""Shared helpers for reading GWAS summary statistics files."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

NUMERIC_COLUMNS = ("pos", "eaf", "beta", "se", "pval", "n")


def read_gwas_summary(path: Path, columns: dict) -> pd.DataFrame:
    """Read a raw GWAS summary file and return a DataFrame with the
    pipeline's canonical column names: snp_id, chr, pos, effect_allele,
    other_allele, eaf, beta, se, pval, n.

    `columns` maps each canonical name to the source column name in the
    file (or None if that field isn't present in this dataset, in which
    case the canonical column is filled with NA).
    """
    df = pd.read_csv(path, sep="\t", dtype=str)

    out = {}
    for canonical, source in columns.items():
        if source is None:
            out[canonical] = pd.NA
        else:
            if source not in df.columns:
                raise ValueError(
                    f"{path}: expected column '{source}' not found "
                    f"(available columns: {list(df.columns)})"
                )
            out[canonical] = df[source]

    result = pd.DataFrame(out)
    for col in NUMERIC_COLUMNS:
        result[col] = pd.to_numeric(result[col], errors="coerce")

    return result
