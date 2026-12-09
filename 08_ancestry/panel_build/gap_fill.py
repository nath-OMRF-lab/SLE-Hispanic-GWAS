#!/usr/bin/env python3
"""Cohort-specific coverage gaps: a stretch > 1 Mb between consecutive harmonized SNVs of one cohort inside which the
other four cohorts share >= 1,000 SNVs per Mb (their imputed data cover it at a density near the genome-wide one, about 2,300 per Mb; this leaves out sparse pericentromeric stretches). In such a gap the SNVs shared by the
other four cohorts are kept (gap-fill), with the gap cohort missing.
usage: gap_fill.py <work_dir> <out_prefix>   (reads <COHORT>_h.bim; writes <out>.gaps.tsv and <out>.ids)"""
import sys
import numpy as np
import pandas as pd

wd, out = sys.argv[1:3]
CO = ["LAMR", "MEX1", "MEX2", "CLM", "YUC"]
B = {c: pd.read_csv(f"{wd}/{c}_h.bim", sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "id", "pos"],
                    dtype={"chr": str, "id": str, "pos": np.int64}) for c in CO}
ids = {c: set(B[c].id) for c in CO}
G, fill = [], set()
for c in CO:
    others = [x for x in CO if x != c]
    sh = set.intersection(*[ids[x] for x in others]) - ids[c]
    shd = B[others[0]][B[others[0]].id.isin(sh)]
    for ch, b in B[c].groupby("chr"):
        p = np.sort(b.pos.to_numpy())
        d = np.diff(p)
        for i in np.where(d > 1_000_000)[0]:
            lo, hi = p[i], p[i + 1]
            s = shd[(shd.chr == ch) & (shd.pos > lo) & (shd.pos < hi)]
            dens = len(s) / ((hi - lo) / 1e6)
            if dens >= 1000:
                G.append(dict(cohort=c, chr=ch, start=lo, end=hi, length_bp=hi - lo, fill_snvs=len(s), per_mb=round(dens, 1)))
                fill |= set(s.id)
pd.DataFrame(G).to_csv(out + ".gaps.tsv", sep="\t", index=False)
open(out + ".ids", "w").write("".join(f"{i}\n" for i in sorted(fill)))
print(pd.DataFrame(G).to_string() if G else "no cohort-specific gaps")
print("gap-fill SNVs:", len(fill))
