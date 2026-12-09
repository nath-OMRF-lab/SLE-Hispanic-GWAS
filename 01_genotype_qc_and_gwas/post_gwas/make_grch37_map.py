#!/usr/bin/env python
"""Make the SNP -> GRCh37 position map used by build_yuc_grch37.py.

RECONSTRUCTION: the article's map was made with pyliftover (UCSC hg38ToHg19 chain) on the YUC variant
set; the original one-off script was not kept. This script performs the same operation.

Usage:
  pip install pyliftover pandas
  python make_grch37_map.py --in Yuc_topmed_imputed_3pc.tsv --out snp_grch37_map.tsv
  (pyliftover downloads the hg38ToHg19 chain file on first use; pass --chain to use a local copy)
"""
import argparse

import pandas as pd
from pyliftover import LiftOver


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True, help="GRCh38 summary statistics with SNP, CHR, BP")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chain", default=None, help="local hg38ToHg19.over.chain.gz (optional)")
    a = ap.parse_args()

    lo = LiftOver(a.chain) if a.chain else LiftOver("hg38", "hg19")
    s = pd.read_csv(a.inp, sep="\t", usecols=["SNP", "CHR", "BP"])
    rows = []
    for snp, c, bp in s.itertuples(index=False):
        hit = lo.convert_coordinate(f"chr{c}", int(bp) - 1)  # pyliftover is 0-based
        if hit:
            rows.append((snp, c, bp, hit[0][0].replace("chr", ""), hit[0][1] + 1))
    pd.DataFrame(rows, columns=["SNP", "CHR_38", "BP_38", "CHR_37", "BP_37"]).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
