#!/usr/bin/env python
"""Covariate-adjusted version of the S8 regional ancestry test (Results; Supplemental Methods "Regional ancestry").

For each of the four Hispanic-dominated novel loci of S8, the per-individual mean AMR dosage over the locus window (RFMix
forward-backward posteriors, same windows and individuals as S8) is tested against case status with
  (1) logistic regression: case ~ AMR dosage + PC1-10 + cohort (OR per AMR copy, Wald P);
  (2) a permutation test (Kennedy): dosage and case status are each residualized on PC1-10 + cohort (least squares), and the
      correlation of the residuals is compared with 10,000 permutations of the dosage residuals within cohort (seed 42).
PCs: the 10-PC PCA of the local-ancestry analysis (<results_dir>/pca/hisp_yuc_pca.eigenvec);
cohort: <panel_dir>/sample_cohort.tsv (FID IID cohort, tab-separated, no header).
  python s8_covariate_adjusted.py <results_dir> <panel_dir> <Hispanic_gwas8484.fam> <out.tsv> [<S8 xlsx to add a sheet to>]
The four windows are those of the run that produced the article values (one random generator shared across the loci in
this order, so the order matters for exact reproduction). Locus codes are those of the earlier locus numbering: the
article reports Loc-93 (ZNF423) here as Loc-91 (ZNF423) and Loc-67 (PCGF5); GPT2 and N4BP1 are not reported.
"""
import os
import sys

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm

RES, PANEL, FAM, OUT = sys.argv[1:5]
XLSX = sys.argv[5] if len(sys.argv) > 5 else None
LOCI = {"Loc-91": ("GPT2", "Novel_14_rs3217619_chr16_46839354_47083953.fb.tsv"),
        "Loc-92": ("N4BP1", "Novel_15_rs12445431_chr16_48796577_48862650.fb.tsv"),
        "Loc-93": ("ZNF423", "Novel_19_rs9938606_chr16_49578163_49679311.fb.tsv"),
        "Loc-67": ("PCGF5", "Novel_20_rs17105176_chr10_92764824_92912341.fb.tsv")}
N_PERM, SEED = 10000, 42

fam = pd.read_csv(FAM, sep=r"\s+", header=None, names=["fid", "iid", "p", "m", "sex", "pheno"], dtype=str)
fam = fam[fam.pheno.isin(["1", "2"])]
fam["key"] = fam.fid + "_" + fam.iid
case = dict(zip(fam.key, (fam.pheno == "2").astype(int)))
pcs = pd.read_csv(os.path.join(RES, "pca", "hisp_yuc_pca.eigenvec"), sep=r"\s+", header=None)
pcs.index = pcs[0].astype(str) + "_" + pcs[1].astype(str)
pcs = pcs.iloc[:, 2:12]
pcs.columns = [f"PC{i}" for i in range(1, 11)]
coh = pd.read_csv(os.path.join(PANEL, "sample_cohort.tsv"), sep="\t", header=None, names=["fid", "iid", "cohort"], dtype=str)
coh.index = coh.fid + "_" + coh.iid
coh = coh.cohort

rows = []
rng = np.random.default_rng(SEED)
for code, (gene, fname) in LOCI.items():
    df = pd.read_csv(os.path.join(RES, "windows", "rfmix_regions", "extracted_full", fname), sep="\t", comment="#")
    pc = [c for c in df.columns if ":::" in c]
    keys = [c.split(":::")[0] for c in pc]
    n = len(pc) // 6                                    # 2 haplotypes x 3 ancestries per individual
    samp = np.array(keys).reshape(n, 2, 3)[:, 0, 0]
    dos = df[pc].to_numpy(float).reshape(len(df), n, 2, 3).sum(axis=2).mean(axis=0)[:, 0]   # AMR = ancestry 0
    d = pd.DataFrame({"amr": dos}, index=samp)
    d = d[d.index.isin(case.keys())]
    d["case"] = [case[k] for k in d.index]
    d = d.join(pcs, how="inner").join(coh.rename("cohort"), how="inner")
    assert len(d) == 8484, (code, len(d))
    C = pd.concat([d[[f"PC{i}" for i in range(1, 11)]], pd.get_dummies(d.cohort, drop_first=True, dtype=float)], axis=1)
    X = sm.add_constant(pd.concat([d[["amr"]], C], axis=1))
    fit = sm.Logit(d.case.astype(float), X).fit(disp=0)
    beta, se, p = fit.params["amr"], fit.bse["amr"], fit.pvalues["amr"]
    Z = sm.add_constant(C).to_numpy()
    rx = d.amr.to_numpy() - Z @ np.linalg.lstsq(Z, d.amr.to_numpy(), rcond=None)[0]
    ry = d.case.to_numpy(float) - Z @ np.linalg.lstsq(Z, d.case.to_numpy(float), rcond=None)[0]
    r_obs = np.corrcoef(rx, ry)[0, 1]
    groups = [np.where(d.cohort.to_numpy() == g)[0] for g in sorted(d.cohort.unique())]
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        perm = rx.copy()
        for g in groups:
            perm[g] = rx[rng.permutation(g)]
        null[i] = np.corrcoef(perm, ry)[0, 1]
    p_perm = (np.sum(np.abs(null) >= abs(r_obs)) + 1) / (N_PERM + 1)
    rows.append(dict(locus=f"{code} ({gene})", n=len(d), cases=int(d.case.sum()), OR_per_AMR_copy=round(float(np.exp(beta)), 3),
                     CI95=f"{np.exp(beta - 1.96 * se):.3f}-{np.exp(beta + 1.96 * se):.3f}", wald_P=f"{p:.2e}",
                     partial_r=round(float(r_obs), 4), perm_P_within_cohort=f"{p_perm:.2e}", n_perm=N_PERM,
                     covariates="PC1-10 + cohort"))
    print(rows[-1])

out = pd.DataFrame(rows)
out.to_csv(OUT, sep="\t", index=False)
if XLSX:
    wb = openpyxl.load_workbook(XLSX)
    if "Covariate-adjusted" in wb.sheetnames:
        del wb["Covariate-adjusted"]
    ws = wb.create_sheet("Covariate-adjusted")
    ws.append(["Covariate-adjusted regional test: case status ~ mean AMR dosage over the locus window + PC1-10 + cohort "
               "(logistic regression, OR per AMR copy and Wald P), and a permutation test of the covariate-residualized "
               "dosage-case correlation with 10,000 permutations within cohort."])
    ws.append([])
    ws.append(list(out.columns))
    for r in out.itertuples(index=False):
        ws.append(list(r))
    wb.save(XLSX)
print("wrote", OUT)
