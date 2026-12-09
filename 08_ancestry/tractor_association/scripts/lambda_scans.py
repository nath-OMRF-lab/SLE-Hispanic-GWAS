"""Genomic inflation (lambda = median chi2(1) / 0.4549) of the Tractor scans (article: multiway AMR haplotype-count
term 1.46, AMR allele-dosage term 1.21, windowed chromosomes, 10 PCs).
Multiway: p_d_AMR, p_h_AMR, p_d_EUR, p_h_EUR, p_d_AFR on the windowed chromosomes (all 11 pooled, and chr10/11/16 pooled)
and on the whole-chromosome runs; collapsed: p_local_ancestry, p_dosage_i, p_dosage_j per model (chr10/11/16 pooled).
Rows with rank_ok false or a skip_reason are excluded (as in the ST10 rule).
Usage: LA_RESULTS_DIR=... python lambda_scans.py <out.tsv>"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import chi2

import os  # noqa: E402
RUNS = {"new_fullyuc": os.environ["LA_RESULTS_DIR"]}   # the article run (the original script also listed an earlier run for comparison)
WIN = [1, 3, 5, 6, 7, 10, 11, 12, 15, 16, 17]


def lam(p):
    p = pd.to_numeric(p, errors="coerce").dropna()
    p = p[(p > 0) & (p <= 1)]
    return np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1), len(p)


rows = []
for run, d in RUNS.items():
    def mw(names):
        fr = []
        for n in names:
            x = pd.read_csv(f"{d}/tractor_gwas_multiway/{n}.multiway.gwas.tsv", sep="\t", low_memory=False)
            x = x[(x["rank_ok"].astype(str).str.lower() == "true") & x["skip_reason"].isna()]
            fr.append(x)
        return pd.concat(fr)
    for label, names in (("multiway windows (11 chr)", [f"chr{c}" for c in WIN]),
                         ("multiway windows chr10/11/16", ["chr10", "chr11", "chr16"]),
                         ("multiway whole chr6", ["chr6_wholechr"]), ("multiway whole chr11", ["chr11_wholechr_v2"]),
                         ("multiway whole chr16", ["chr16_wholechr"])):
        x = mw(names)
        for m in ("p_d_AMR", "p_d_EUR", "p_d_AFR", "p_h_AMR", "p_h_EUR"):
            l, n = lam(x[m])
            rows.append([run, label, m, round(l, 3), n])
    for model in ("AMR_Non_AMR", "EUR_Non_EUR"):
        x = pd.concat([pd.read_csv(f"{d}/tractor_gwas_collapsed/chr{c}.model_{model}.gwas.tsv", sep="\t", low_memory=False) for c in (10, 11, 16)])
        for m in ("p_local_ancestry", "p_dosage_i", "p_dosage_j"):
            l, n = lam(x[m])
            rows.append([run, f"collapsed {model} chr10/11/16", m, round(l, 3), n])
out = pd.DataFrame(rows, columns=["run", "scan", "term", "lambda", "n_variants"])
w = out.pivot_table(index=["scan", "term"], columns="run", values="lambda").reset_index()
out.to_csv(sys.argv[1], sep="\t", index=False)
print(w.to_string(index=False))
