#!/usr/bin/env python
"""Move the YUC summary statistics from GRCh38 to GRCh37 (CHR/BP only).

YUC was analysed on TOPMed-imputed dosages, which are on GRCh38; all other cohorts are on GRCh37.
Alleles, beta, se, p, eaf and n are not changed; only BP is replaced by the GRCh37 position.

The article run reused a SNP -> GRCh37 BP map made earlier by lifting over the same variant set
(see make_grch37_map.py); this script applies that map:
  * SNP IDs that are not unique on either side are dropped before joining (about 1,400 of 7.75 M);
  * variants whose chromosome differs between builds are dropped;
  * variants without a GRCh37 position are dropped (same as a failed liftover).

Usage:
  python build_yuc_grch37.py --map snp_grch37_map.tsv --in Yuc_topmed_imputed_3pc.tsv --out Yuc_topmed_imputed_3pc_GRCh37.tsv
  --map: tab-separated, columns SNP, CHR_38, BP_38, CHR_37, BP_37 (from make_grch37_map.py)
  --in : gwassnakemake formatted summary statistics (columns include SNP, CHR, BP)
"""
import argparse
import sys

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    m = pd.read_csv(a.map, sep="\t")
    dup = m["SNP"].duplicated(keep=False)
    if dup.any():
        print(f"Excluding {m.loc[dup, 'SNP'].nunique()} non-unique SNP ids", file=sys.stderr)
    m = m[~dup]
    bad = m["CHR_38"].astype(str) != m["CHR_37"].astype(str)
    if bad.any():
        print(f"Dropping {int(bad.sum())} SNPs whose chromosome differs between builds", file=sys.stderr)
    bp_map = m[~bad].set_index("SNP")["BP_37"]

    s = pd.read_csv(a.inp, sep="\t")
    n0 = len(s)
    s["BP37"] = s["SNP"].map(bp_map)
    s = s[s["BP37"].notna()].copy()
    s["BP"] = s["BP37"].astype("int64")
    s = s.drop(columns=["BP37"])
    print(f"{n0} -> {len(s)} rows ({n0 - len(s)} without a GRCh37 position dropped)", file=sys.stderr)
    s.to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
