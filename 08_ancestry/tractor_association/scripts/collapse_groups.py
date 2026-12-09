#!/usr/bin/env python3
"""Collapsed two-group Tractor tables for the full-YUC run.

Same computation as rule collapse_ancestry_dosage_counts_chr
(rules/collapse_ancestry_dosage_counts.smk, function
_collapse_ancestry_tables_to_path, chunk_rows 10000): per SNP and sample,
group value = sum of the member ancestries' dosage (or hapcount) values.
Run for both groupings the earlier analysis used:
AMR vs Non_AMR (EUR+AFR) and EUR vs Non_EUR (AMR+AFR); codes AMR 0, EUR 1, AFR 2.
Usage: collapse_groups.py <tractor_dir> <out_dir> <chr> [<chr> ...]
"""
import os
import sys
import pandas as pd

CODES = {"AMR": "0", "EUR": "1", "AFR": "2"}
GROUPINGS = [("AMR", ["AMR"], "Non_AMR", ["EUR", "AFR"]),
             ("EUR", ["EUR"], "Non_EUR", ["AMR", "AFR"])]
CHUNK = 10000


def collapse(paths, out):
    readers = [pd.read_csv(p, sep="\t", low_memory=False, chunksize=CHUNK) for p in paths]
    colnames = key_cols = value_cols = None
    idx = 0
    rows = 0
    while True:
        chunks = []
        for r in readers:
            try:
                chunks.append(next(r))
            except StopIteration:
                chunks.append(None)
        if all(c is None for c in chunks):
            break
        if any(c is None for c in chunks):
            raise ValueError("row-count mismatch")
        base = chunks[0]
        if colnames is None:
            colnames = list(base.columns)
            key_cols = [c for c in ["CHROM", "POS", "ID", "REF", "ALT"] if c in colnames]
            value_cols = [c for c in colnames if c not in key_cols]
        summed = base[value_cols].apply(pd.to_numeric, errors="coerce")
        if (summed.isna() & base[value_cols].notna()).any().any():
            raise ValueError(f"non-numeric value in {paths[0]} chunk {idx}")
        for p, fr in zip(paths[1:], chunks[1:]):
            if list(fr.columns) != colnames:
                raise ValueError(f"column mismatch {p}")
            if not fr[key_cols].equals(base[key_cols]):
                raise ValueError(f"variant row mismatch {p} chunk {idx}")
            v = fr[value_cols].apply(pd.to_numeric, errors="coerce")
            if (v.isna() & fr[value_cols].notna()).any().any():
                raise ValueError(f"non-numeric value in {p} chunk {idx}")
            summed = summed.add(v, fill_value=0)
        o = base.copy()
        o[value_cols] = summed
        o = o[colnames]
        o.to_csv(out, sep="\t", index=False, mode="w" if idx == 0 else "a", header=(idx == 0))
        rows += len(o)
        idx += 1
    return rows


def main():
    tdir, odir = sys.argv[1], sys.argv[2]
    os.makedirs(odir, exist_ok=True)
    for c in sys.argv[3:]:
        for g1, a1, g2, a2 in GROUPINGS:
            for name, ancs in ((g1, a1), (g2, a2)):
                for kind in ("dosage", "hapcount"):
                    paths = [os.path.join(tdir, f"chr{c}.phased.anc{CODES[a]}.{kind}.txt") for a in ancs]
                    out = os.path.join(odir, f"chr{c}.phased.{name}.{kind}.txt")
                    n = collapse(paths, out)
                    print(f"chr{c} {name} {kind}: {n} rows", flush=True)


if __name__ == "__main__":
    main()
