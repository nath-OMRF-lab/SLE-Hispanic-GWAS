#!/usr/bin/env python3
"""Allele-frequency check of strand-ambiguous (A/T, C/G) SNVs across the five cohorts.

For every cohort c and SNV: d_c = |AF_c - AF_loo(c)|, AF = ALT allele frequency, AF_loo(c) = allele-count-weighted ALT
frequency of the other four cohorts. T_c = 99.9th percentile of d_c over the non-ambiguous SNVs (data-driven, so that the
cohort's own ancestry difference from the others, largest for YUC, sets its tolerance).
An ambiguous SNV is dropped when (i) pooled MAF is in [0.40, 0.50] (a strand flip cannot be detected from frequency), or
(ii) in any cohort d_c > T_c, or (iii) in any cohort the flipped frequency fits better: |AF_c - (1 - AF_loo)| < d_c.
Forced lead SNVs are never dropped. The same flags are computed for the non-ambiguous SNVs (reference distribution).
usage: amb_af_filter.py <freq_dir with {COHORT}.afreq> <ambiguous_ids> <forced_ids> <out_prefix>"""
import sys
import numpy as np
import pandas as pd

fd, amb_p, forced_p, out = sys.argv[1:5]
CO = ["LAMR", "MEX1", "MEX2", "CLM", "YUC"]
AF, N = {}, {}
for c in CO:
    d = pd.read_csv(f"{fd}/{c}.afreq", sep="\t", usecols=["ID", "ALT_FREQS", "OBS_CT"]).set_index("ID")
    AF[c], N[c] = d.ALT_FREQS, d.OBS_CT
AF, N = pd.DataFrame(AF), pd.DataFrame(N)
amb = set(open(amb_p).read().split())
forced = set(open(forced_p).read().split())
isamb = AF.index.isin(amb)
tot = (AF * N).sum(1) / N.sum(1)
maf = np.minimum(tot, 1 - tot)
D, DF = {}, {}
for c in CO:
    o = [x for x in CO if x != c]
    loo = (AF[o] * N[o]).sum(1) / N[o].sum(1)
    D[c] = (AF[c] - loo).abs()
    DF[c] = (AF[c] - (1 - loo)).abs()
D, DF = pd.DataFrame(D), pd.DataFrame(DF)
T = {c: float(np.nanquantile(D.loc[~isamb, c], 0.999)) for c in CO}
f_maf = (maf >= 0.40) & (maf <= 0.50)
f_dev = pd.concat([D[c] > T[c] for c in CO], axis=1).any(axis=1)
f_flip = pd.concat([DF[c] < D[c] for c in CO], axis=1).any(axis=1)
fail = f_maf | f_dev | f_flip
isforced = AF.index.isin(forced)
drop = isamb & fail & ~isforced
pd.Series(AF.index[drop]).to_csv(out + ".drop", index=False, header=False)
L = []
L.append(f"SNVs checked (shared by all five cohorts, missingness < 0.02): {len(AF)}; ambiguous (A/T, C/G): {int(isamb.sum())}")
L.append("T_c (99.9th percentile of |AF_c - AF_other four| over non-ambiguous SNVs): " + ", ".join(f"{c} {T[c]:.4f}" for c in CO))
for nm, m in [("non-ambiguous", ~isamb), ("ambiguous", isamb)]:
    L.append(f"{nm}: pooled MAF 0.40-0.50 {int((f_maf & m).sum())}; d_c > T_c in any cohort {int((f_dev & m).sum())}; "
             f"flipped frequency fits better in any cohort {int((f_flip & m).sum())}; any of these {int((fail & m).sum())} "
             f"({(fail & m).sum() / max(m.sum(), 1):.4%})")
L.append(f"ambiguous dropped: {int(drop.sum())}; ambiguous kept: {int((isamb & ~drop).sum())} "
         f"(forced leads among ambiguous failing the check, kept: {int((isamb & fail & isforced).sum())})")
rows = []
for c in CO:
    for nm, m in [("non-ambiguous", ~isamb), ("ambiguous_all", isamb), ("ambiguous_kept", isamb & ~drop),
                  ("non-ambiguous_MAF<0.40", ~isamb & ~f_maf), ("ambiguous_MAF<0.40", isamb & ~f_maf)]:
        q = np.nanquantile(D.loc[m, c], [0.5, 0.9, 0.99, 0.999]) if m.sum() else [np.nan] * 4
        rows.append(dict(cohort=c, set=nm, n=int(m.sum()), median=q[0], p90=q[1], p99=q[2], p999=q[3],
                         max=float(D.loc[m, c].max()) if m.sum() else np.nan))
pd.DataFrame(rows).to_csv(out + ".distributions.tsv", sep="\t", index=False, float_format="%.4f")
open(out + ".summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print(pd.DataFrame(rows).to_string(float_format=lambda x: f"{x:.4f}"))
