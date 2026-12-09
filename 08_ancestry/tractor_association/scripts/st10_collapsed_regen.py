#!/usr/bin/env python
"""Locus-level results of the collapsed Tractor scans (Supplementary Table ST10 sheets 'Collapsed AMR vs Non-AMR' and
'Collapsed EUR vs Non-EUR'; Results: AMR ancestry increased risk at MAP4K2 and PCGF5 and decreased it at ZNF423).

Rule: for each (locus, metric) row of the ST10 sheet ('Local ancestry (X)' = local_ancestry, 'X dosage' = dosage_i,
'Non_X dosage' = dosage_j), the variant with the lowest P within +/-W (500 kb) of the locus lead SNP, among variants
whose fit is not degenerate (|beta| < 10 in every term); exp(beta) of the linear model (Hail linreg; not an odds ratio).
The rows to fill (locus code, gene, metric) are read from the ST10 workbook (the published Supplementary Table ST10).

  LA_RESULTS_DIR=... python st10_collapsed_regen.py <ST10.xlsx> <locus_master.tsv> <out dir>
  locus_master.tsv: the 107-locus table (columns code, chr, lead_snp_pos)
Output: <out dir>/collapsed_besthit_c12fix.tsv
(The original script also had a --validate mode against archived scan outputs; it is left out.)
"""
import csv
import math
import os
import sys

import openpyxl
import pandas as pd

ST10, LM, OUTD = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUTD, exist_ok=True)
D = os.path.join(os.environ["LA_RESULTS_DIR"], "tractor_gwas_collapsed")
W = int(os.environ.get("COLLAPSED_W", "500000"))   # article: +/-500 kb
lm = {m["code"]: m for m in csv.DictReader(open(LM, encoding="utf-8"), delimiter="\t")}
SHEETS = {"Collapsed AMR vs Non-AMR": ("AMR", "Non_AMR"), "Collapsed EUR vs Non-EUR": ("EUR", "Non_EUR")}
cache = {}


def load(chrom, i, j):
    k = (chrom, i)
    if k not in cache:
        cache[k] = pd.read_csv(f"{D}/chr{chrom}.model_{i}_{j}.gwas.tsv", sep="\t", low_memory=False)
    return cache[k]


wb = openpyxl.load_workbook(ST10, read_only=True)
rows = []
for sheet, (i, j) in SHEETS.items():
    for r in list(wb[sheet].iter_rows(values_only=True))[3:]:
        if not r or not r[0]:
            continue
        code, gene, metric, dist, orv, direc, p = r[:7]
        col = "local_ancestry" if metric.startswith("Local") else ("dosage_j" if metric.startswith("Non") else "dosage_i")
        chrom = str(lm[code]["chr"])                 # by locus code
        center = int(lm[code]["lead_snp_pos"])       # window centred on the locus lead SNP
        d = load(chrom, i, j)
        w = d[(d["POS"] >= center - W) & (d["POS"] <= center + W)].copy()
        w["_p"] = pd.to_numeric(w[f"p_{col}"], errors="coerce")
        w["_b"] = pd.to_numeric(w[f"beta_{col}"], errors="coerce")
        bc = ["beta_local_ancestry", "beta_dosage_i", "beta_dosage_j"]
        anyb = (w[bc].apply(pd.to_numeric, errors="coerce").abs() >= 10).any(axis=1)   # degenerate fit in any term
        w = w[w["_p"].notna() & ~anyb]
        b = w.loc[w["_p"].idxmin()]
        rows.append(dict(sheet=sheet, code=code, gene=gene, metric=metric, snp=b["ID"], pos=int(b["POS"]), center=center,
                         dist_kb=round(abs(int(b["POS"]) - center) / 1000), exp_beta=math.exp(b["_b"]), p=float(b["_p"]),
                         n=int(b["n"])))
pd.DataFrame(rows).to_csv(os.path.join(OUTD, "collapsed_besthit_c12fix.tsv"), sep="\t", index=False)
print("wrote collapsed_besthit_c12fix.tsv; n =", sorted({r['n'] for r in rows}))
