#!/usr/bin/env python3
"""Local-ancestry association scan for the Manhattan plot of Figure 3B.

python3 la_scan.py <src> <chr> <out.tsv> [bin_bp=10000]
For one inference run (src = windows | wc1116 | wc6 | rest110) and chromosome: the first Tractor marker in every bin_bp
bin of $LA_RESULTS_DIR/<src>/tractor/chr<chr>.phased.anc{0,1}.hapcount.txt (anc0 = AMR, anc1 = EUR), and
per marker the same models as la_110loci.py (logistic, 10 PCs):
  SLE ~ hap_AMR + hap_EUR + PC1..10  ->  AMR vs EUR OR = exp(b_AMR - b_EUR), Wald P (full covariance)
  SLE ~ hap_AMR + PC1..10 and SLE ~ hap_EUR + PC1..10  ->  per-ancestry P.
Phenotype and PCs: tractor_gwas_multiway/chr16.multiway.gwas.tsv.{phenotype,pca}.tsv (8,484 individuals).
Logistic fits by Newton-Raphson (numpy only).
"""
import math
import os
import sys

import numpy as np

src, chrom, out = sys.argv[1], sys.argv[2], sys.argv[3]
BIN = int(sys.argv[4]) if len(sys.argv) > 4 else 10000
R = os.environ["LA_RESULTS_DIR"]   # results root of the local-ancestry runs (windows/, wc6/, wc1116/, rest110/, tractor_gwas_multiway/)


def table(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    return h, rows


ph, prow = table(f"{R}/tractor_gwas_multiway/chr16.multiway.gwas.tsv.phenotype.tsv")
y_of = {r[ph.index("sample_id")]: float(r[ph.index("y")]) for r in prow}
ch, crow = table(f"{R}/tractor_gwas_multiway/chr16.multiway.gwas.tsv.pca.tsv")
pc_cols = [c for c in ch if c != "sample_id"]
assert len(pc_cols) == 10, pc_cols
pc_of = {r[ch.index("sample_id")]: [float(r[ch.index(c)]) for c in pc_cols] for r in crow}
EXACT = set(y_of)


def norm_id(c):
    """Tractor sample columns are 'IID_IID' (the ID written twice); IIDs can themselves contain '_'."""
    if c in EXACT:
        return c
    n = len(c); h = (n - 1) // 2
    return c[:h] if n % 2 == 1 and c[h] == "_" and c[:h] == c[h + 1:] else c


def logit(X, y, it=30):
    b = np.zeros(X.shape[1])
    for _ in range(it):
        eta = X @ b
        p = 1 / (1 + np.exp(-eta))
        w = p * (1 - p)
        H = X.T @ (X * w[:, None])
        g = X.T @ (y - p)
        step = np.linalg.solve(H, g)
        b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    p = 1 / (1 + np.exp(-(X @ b)))
    V = np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))
    return b, V


def p_chi1(z2):
    return math.erfc(math.sqrt(z2 / 2)) if z2 > 0 else 1.0


f0 = open(f"{R}/{src}/tractor/chr{chrom}.phased.anc0.hapcount.txt")
f1 = open(f"{R}/{src}/tractor/chr{chrom}.phased.anc1.hapcount.txt")
h0 = f0.readline().rstrip("\n").split("\t")
h1 = f1.readline().rstrip("\n").split("\t")
assert h0 == h1 and h0[:5] == ["CHROM", "POS", "ID", "REF", "ALT"], h0[:6]
ids = [norm_id(c) for c in h0[5:]]
keep = [i for i, s in enumerate(ids) if s in y_of and s in pc_of]
assert len(keep) == 8484, len(keep)
y = np.array([y_of[ids[i]] for i in keep])
PC = np.array([pc_of[ids[i]] for i in keep])
one = np.ones((len(keep), 1))
last_bin = None
with open(out, "w") as o:
    o.write("src\tCHROM\tPOS\tID\tAMR_hap_freq\tEUR_hap_freq\tbeta_AMR\tP_AMR\tbeta_EUR\tP_EUR\tOR_AMRvsEUR\tlo\thi\tP_AMRvsEUR\n")
    n = 0
    for l0, l1 in zip(f0, f1):
        a0 = l0.split("\t", 3)
        b = int(a0[1]) // BIN
        if b == last_bin:
            continue
        last_bin = b
        s0 = l0.rstrip("\n").split("\t"); s1 = l1.rstrip("\n").split("\t")
        assert s0[1] == s1[1], (s0[:2], s1[:2])
        amr = np.array(s0[5:], float)[keep]; eur = np.array(s1[5:], float)[keep]
        if amr.std() == 0 or eur.std() == 0:
            continue
        try:
            bj, Vj = logit(np.hstack([one, amr[:, None], eur[:, None], PC]), y)
            d = bj[1] - bj[2]; se = math.sqrt(Vj[1, 1] + Vj[2, 2] - 2 * Vj[1, 2])
            ba, Va = logit(np.hstack([one, amr[:, None], PC]), y)
            be, Ve = logit(np.hstack([one, eur[:, None], PC]), y)
        except np.linalg.LinAlgError:
            continue
        o.write(f"{src}\t{s0[0]}\t{s0[1]}\t{s0[2]}\t{amr.mean() / 2:.4f}\t{eur.mean() / 2:.4f}\t"
                f"{ba[1]:.5f}\t{p_chi1(ba[1] ** 2 / Va[1, 1]):.4e}\t{be[1]:.5f}\t{p_chi1(be[1] ** 2 / Ve[1, 1]):.4e}\t"
                f"{math.exp(d):.5f}\t{math.exp(d - 1.96 * se):.5f}\t{math.exp(d + 1.96 * se):.5f}\t{p_chi1((d / se) ** 2):.4e}\n")
        n += 1
print(f"{src} chr{chrom}: {n} markers")
