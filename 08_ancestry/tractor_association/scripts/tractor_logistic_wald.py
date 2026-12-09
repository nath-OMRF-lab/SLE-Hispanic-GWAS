#!/usr/bin/env python
"""Per-allele effects at the lead SNPs of the Hispanic-dominated loci (Results; Supplementary Figure S9): logistic
Tractor model + Wald test of AMR vs EUR allele effect.

Per SNP, same design as the pipeline's multiway Tractor model (tractor_gwas_multiway_chr.py; reference ancestry AFR):
  SLE ~ 1 + hapcount_AMR + hapcount_EUR + dosage_AMR + dosage_EUR + dosage_AFR + PC1..PC10
but fitted by LOGISTIC regression (statsmodels Logit), so exp(beta_dosage_k) is a true OR per copy of the allele on
ancestry-k haplotypes. Wald test of beta_AMR = beta_EUR uses the model's full covariance matrix:
  W = (b_AMR - b_EUR)^2 / (V_AMR + V_EUR - 2 Cov(AMR, EUR)),  1 df chi-square.
Validation: the same design fitted by OLS must reproduce the pipeline's linear (hl.agg.linreg) betas at each SNP.
Inputs: $LA_RESULTS_DIR/{leadsnp_extract (extracts.sbatch tasks 0-2), tractor_gwas_multiway (scans, phenotype, PCs)}.
anc0 = AMR, anc1 = EUR, anc2 = AFR. Output: <out dir>/tractor_logistic_wald.tsv
  LA_RESULTS_DIR=... python tractor_logistic_wald.py <out dir>
Gene names are the labels used when the script ran: MEN1 = Loc-71 (MAP4K2), LINC00502 = Loc-67 (PCGF5),
ZNF423 = Loc-91 (ZNF423) of the article; N4BP1 (rs1362581) lies in the merged chromosome 16 locus Loc-91 and is not
reported separately in the article.
"""
import csv
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
# lead-SNP extracts (R) and multiway scans / phenotype / PCs (R8): both under the results root of the local-ancestry runs
R = R8 = os.environ["LA_RESULTS_DIR"].rstrip("/\\")
OUTD = sys.argv[1]
os.makedirs(OUTD, exist_ok=True)
ANC = {0: "AMR", 1: "EUR", 2: "AFR"}
# 2026-10-06: lead SNPs (lowest P across His-METAL 5, METAL 9, MR-MEGA 9); effect allele = METAL Allele1
LOCI = [("MEN1", "11", "rs2301564", 64567692, "C"), ("N4BP1", "16", "rs1362581", 48862650, "T"),
        ("LINC00502", "10", "rs734627", 92862341, "A"), ("ZNF423", "16", "rs9938606", 49629206, "C")]


EXACT = set()   # sample IDs present verbatim in the phenotype file (filled when it is read)

def load(chrom, a, kind, pos):
    df = pd.read_csv(f"{R}/leadsnp_extract/chr{chrom}.anc{a}.{kind}.lead.txt", sep="\t")
    row = df[df["POS"] == pos]
    assert len(row) == 1, (chrom, a, kind, pos, len(row))
    row = row.iloc[0]
    vals = row.iloc[5:].astype(float)
    vals.index = [c if c in EXACT else (c.split("_")[0] if c.count("_") == 1 and c.split("_")[0] == c.split("_")[1] else c) for c in vals.index]
    return vals, row["REF"], row["ALT"], row["ID"]


def pipeline_linear(chrom, pos):
    with open(f"{R8}/tractor_gwas_multiway/chr{chrom}.multiway.gwas.tsv") as f:
        h = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.split("\t", 3)
            if int(p[2]) == pos:
                return dict(zip(h, line.rstrip("\n").split("\t")))


out = []
for gene, chrom, rs, pos, ea in LOCI:
    phe = pd.read_csv(f"{R8}/tractor_gwas_multiway/chr{chrom}.multiway.gwas.tsv.phenotype.tsv", sep="\t").set_index("sample_id")["y"]
    EXACT.update(phe.index)   # 2026-10-07: exact sample IDs first (two people share IID 'C12'; Tractor re-run with fixed aliases)
    pcs = pd.read_csv(f"{R8}/tractor_gwas_multiway/chr{chrom}.multiway.gwas.tsv.pca.tsv", sep="\t").set_index("sample_id")
    X = {}
    for a, lab in ANC.items():
        d, ref, alt, sid = load(chrom, a, "dosage", pos)
        X[f"dose_{lab}"] = d
        if lab != "AFR":
            X[f"hap_{lab}"], *_ = load(chrom, a, "hapcount", pos)
    X = pd.DataFrame(X)
    df = X.join(phe, how="inner").join(pcs, how="inner").dropna()
    cols = ["hap_AMR", "hap_EUR", "dose_AMR", "dose_EUR", "dose_AFR"] + [c for c in pcs.columns]
    Xm = sm.add_constant(df[cols].astype(float)); y = df["y"].astype(float)
    # --- validation: OLS vs pipeline linreg
    ols = sm.OLS(y, Xm).fit()
    lin = pipeline_linear(chrom, pos)
    ok = all(abs(ols.params[f"dose_{k}"] - float(lin[f"beta_d_{k}"])) < 1e-3 for k in ("AMR", "EUR", "AFR"))
    # --- logistic refit
    lg = sm.Logit(y, Xm).fit(disp=0, maxiter=200)
    s = 1 if alt.upper() == ea else -1                 # orient to the GWAS effect allele
    bA, bE, bF = (s * lg.params[f"dose_{k}"] for k in ("AMR", "EUR", "AFR"))
    V = lg.cov_params()
    vA, vE, cAE = V.loc["dose_AMR", "dose_AMR"], V.loc["dose_EUR", "dose_EUR"], V.loc["dose_AMR", "dose_EUR"]
    W = (bA - bE) ** 2 / (vA + vE - 2 * cAE)
    pW = chi2.sf(W, 1)
    # effect-allele frequency on each ancestral background (ALT copies / haplotypes of that ancestry), oriented to ea
    haps = {"AMR": df["hap_AMR"].sum(), "EUR": df["hap_EUR"].sum(), "AFR": 2 * len(df) - df["hap_AMR"].sum() - df["hap_EUR"].sum()}
    frq = {k: df[f"dose_{k}"].sum() / haps[k] for k in ANC.values()}
    frq = {k: (v if s == 1 else 1 - v) for k, v in frq.items()}
    ci = lambda b, v: f"{np.exp(b):.3f} ({np.exp(b - 1.96 * np.sqrt(v)):.3f}-{np.exp(b + 1.96 * np.sqrt(v)):.3f})"
    r = {"gene": gene, "lead_snp": rs, "effect_allele": ea, "N": len(df), "n_cases": int(y.sum()),
         "linear_model_reproduces_pipeline": ok,
         "AMR_OR (95% CI)": ci(bA, vA), "AMR_P": lg.pvalues["dose_AMR"],
         "EUR_OR (95% CI)": ci(bE, vE), "EUR_P": lg.pvalues["dose_EUR"],
         "AFR_OR (95% CI)": ci(bF, V.loc["dose_AFR", "dose_AFR"]), "AFR_P": lg.pvalues["dose_AFR"],
         "EA_freq_AMR_haplotypes": round(frq["AMR"], 4), "EA_freq_EUR_haplotypes": round(frq["EUR"], 4),
         "EA_freq_AFR_haplotypes": round(frq["AFR"], 4),
         "EA_copies_on_EUR_haplotypes": round(df["dose_EUR"].sum() if s == 1 else haps["EUR"] - df["dose_EUR"].sum()),
         "Wald_chi2_AMR_vs_EUR": round(W, 3), "Wald_P_AMR_vs_EUR": pW}
    out.append(r)
    print(r)
with open(os.path.join(OUTD, "tractor_logistic_wald.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
