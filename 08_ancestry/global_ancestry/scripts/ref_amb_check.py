#!/usr/bin/env python3
"""Strand check of strand-ambiguous (A/T, C/G) SNVs shared by the study panel and a reference panel.

(a) allele match: the reference REF/ALT (from its VCF) must equal the study REF/ALT (GRCh37 REF) without a flip;
(b) frequency: the study's pooled ALT frequency is regressed on the reference group ALT frequencies (AMR, EUR, AFR;
    least squares, fitted on the shared non-ambiguous SNVs). An ambiguous SNV is dropped when |residual| exceeds the
    99.9th percentile of |residual| over the non-ambiguous SNVs, when the prediction from flipped reference frequencies
    (1 - f) fits better, or when the study MAF is in [0.40, 0.50].
usage: ref_amb_check.py --study-bim B --ref-bims 'glob' --study-afreq F --ref-afreq AMR=F EUR=F AFR=F --out PREFIX
Frequency files: plink2 .afreq (any allele order; aligned here by allele letters). Writes PREFIX.exclude and PREFIX.summary.txt."""
import argparse, glob
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--study-bim"); ap.add_argument("--ref-bims"); ap.add_argument("--study-afreq")
ap.add_argument("--ref-afreq", nargs="+"); ap.add_argument("--ids"); ap.add_argument("--out")
a = ap.parse_args()
ids = set(open(a.ids).read().split())
def bim(p):
    b = pd.read_csv(p, sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "alt", "ref"], dtype=str)
    b = b[b.id.isin(ids)].set_index("id")[["ref", "alt"]]
    return b[~b.index.duplicated(keep=False)]
S = bim(a.study_bim)
R = pd.concat([bim(p) for p in sorted(glob.glob(a.ref_bims))])
R = R[~R.index.duplicated(keep=False)]
def freq(p, allele):
    f = pd.read_csv(p, sep="\t").rename(columns={"#CHROM": "CHROM"}).set_index("ID")
    f = f[f.index.isin(allele.index)]
    al = allele.reindex(f.index)
    out = np.where(f.ALT == al, f.ALT_FREQS, np.where(f.REF == al, 1 - f.ALT_FREQS, np.nan))
    return pd.Series(out, index=f.index)
amb = (S.ref + S.alt).isin(["AT", "TA", "CG", "GC"])
fs = freq(a.study_afreq, S.alt)
G = {}
for kv in a.ref_afreq:
    g, p = kv.split("=")
    G[g] = freq(p, S.alt)
d = pd.DataFrame(G).join(fs.rename("study")).join(amb.rename("amb")).dropna()
Rj = R.reindex(d.index)
same = (Rj.ref == S.reindex(d.index).ref) & (Rj.alt == S.reindex(d.index).alt)
X = d[list(G)].to_numpy(); y = d.study.to_numpy()
na = ~d.amb.to_numpy()
w, *_ = np.linalg.lstsq(X[na], y[na], rcond=None)
pred = X @ w
pred_flip = (1 - X) @ w
res = np.abs(y - pred); res_flip = np.abs(y - pred_flip)
T = float(np.quantile(res[na], 0.999))
maf = np.minimum(y, 1 - y)
fail_allele = d.amb.to_numpy() & ~same.to_numpy()
fail_res = res > T
fail_flip = res_flip < res
fail_maf = (maf >= 0.40) & (maf <= 0.50)
drop = d.amb.to_numpy() & (fail_allele | fail_res | fail_flip | fail_maf)
missing_amb = set(S.index[amb]) - set(d.index)  # ambiguous without frequencies in study or reference
excl = sorted(set(d.index[drop]) | missing_amb)
open(a.out + ".exclude", "w").write("\n".join(excl) + ("\n" if excl else ""))
L = [f"shared SNVs with frequencies: {len(d)}; ambiguous: {int(d.amb.sum())}",
     f"regression weights (study ALT freq ~ {'+'.join(G)}): " + ", ".join(f"{g} {x:.3f}" for g, x in zip(G, w)),
     f"|residual| 99.9th percentile over non-ambiguous SNVs (threshold): {T:.4f}; median non-ambiguous {np.median(res[na]):.4f}, "
     f"median ambiguous {np.median(res[~na]) if (~na).any() else float('nan'):.4f}",
     f"non-ambiguous failing the same frequency rules (reference rate): residual {int((fail_res & na).sum())}, flip fits better {int((fail_flip & na).sum())}",
     f"ambiguous: REF/ALT differ from reference {int(fail_allele.sum())}; residual > threshold {int((fail_res & ~na).sum())}; "
     f"flip fits better {int((fail_flip & ~na).sum())}; MAF 0.40-0.50 {int((fail_maf & ~na).sum())}; without frequencies {len(missing_amb)}",
     f"ambiguous excluded: {len(excl)}; ambiguous kept: {int(d.amb.sum()) - int(drop.sum())}"]
open(a.out + ".summary.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
