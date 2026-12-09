#!/usr/bin/env python
"""Regional ancestry test at the Hispanic-dominated novel loci (Supplementary Figure / Table S8; Results).

For each locus, the per-individual AMR local-ancestry dosage is the mean over the locus window of the RFMix
forward-backward posteriors (sum of the two haplotypes, 0-2 copies). Case status is regressed on it by logistic
regression (observed beta / OR per AMR copy, no covariates); case/control labels are then permuted 10,000 times
(seed 42, dosages fixed) and the point-biserial correlation compared with its permutation null (empirical two-sided P,
+1 corrected). The permutation P is invariant to using the correlation instead of the logistic beta.
Loci (article): Loc-67 (PCGF5) and Loc-91 (ZNF423; window around its lead SNP rs9938606), in this order (one random
generator is shared across the loci, so the order matters for exact reproduction).

Inputs: the .fb.tsv slices written by extracts.sbatch task 3 ($LA_RESULTS_DIR/windows/rfmix_regions/extracted_full) and
the PLINK .fam of the 8,484 individuals of the association analyses (phenotype 2 = case, 1 = control).
  LA_RESULTS_DIR=... python build_s8_permutation.py <Hispanic_gwas8484.fam> <out.tsv>
(From the original figure builder build_s8_figure.py; the figure, legend and Excel writing are left out.)
"""
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm

FAM, OUT = sys.argv[1], sys.argv[2]
FB = os.path.join(os.environ["LA_RESULTS_DIR"], "windows", "rfmix_regions", "extracted_full")
LOCI = {
    "Loc-67": ("PCGF5", os.path.join(FB, "Novel_20_rs17105176_chr10_92764824_92912341.fb.tsv")),
    "Loc-91": ("ZNF423", os.path.join(FB, "Novel_19_rs9938606_chr16_49578163_49679311.fb.tsv")),
}
ANC_LABELS = {"0": "AMR", "1": "EUR", "2": "AFR"}
TARGET_ANC = "AMR"
N_PERM = 10000
SEED = 42

fam = pd.read_csv(FAM, sep=r"\s+", header=None,
                   names=["fid", "iid", "pid", "mid", "sex", "pheno"], dtype=str)
fam["group"] = np.where(fam["pheno"] == "2", "case", np.where(fam["pheno"] == "1", "control", None))
fam = fam.dropna(subset=["group"])
fam["sample_pair"] = fam["fid"] + "_" + fam["iid"]
fam_group = dict(zip(fam["sample_pair"], fam["group"]))


def load_region_dosage(fb_path, fam_group, ancestry_labels):
    df = pd.read_csv(fb_path, sep="\t", comment="#")
    meta_cols = ["chromosome", "physical_position", "genetic_position", "genetic_marker_index"]
    prob_cols = [c for c in df.columns if c not in meta_cols]

    anc_codes_sorted = sorted(ancestry_labels, key=int)
    n_anc = len(anc_codes_sorted)
    n_samples = len(prob_cols) // (2 * n_anc)

    parts = np.array([c.split(":::") for c in prob_cols])
    sample_pair_col = parts[:, 0]
    sample_grid = sample_pair_col.reshape(n_samples, 2, n_anc)
    sample_pair_per_sample = sample_grid[:, 0, 0]
    group_per_sample = np.array([fam_group.get(sp) for sp in sample_pair_per_sample], dtype=object)

    values = df[prob_cols].to_numpy(dtype=np.float64).reshape(len(df), n_samples, 2, n_anc)
    dosage = values.sum(axis=2).mean(axis=0)  # (n_samples, n_anc)

    return dosage, group_per_sample, anc_codes_sorted


def fit_logistic(dosage, is_case):
    X = sm.add_constant(dosage.astype(float))
    y = is_case.astype(float)
    model = sm.Logit(y, X).fit(disp=0)
    return model.params[1]  # beta (log-odds per +1 copy)


def perm_correlations(dosage, is_case, n_perm, rng):
    """Vectorized permutation null of the point-biserial (Pearson) correlation
    between dosage and case status -- tests the identical null hypothesis
    ("no association between ancestry dosage and case status") as the
    logistic regression beta, but 10,000 permutations run in milliseconds
    instead of minutes since no iterative model-fitting is needed per
    permutation. The permutation p-value is invariant to this monotonic
    substitution of test statistic."""
    n = len(dosage)
    d = dosage - dosage.mean()
    d_ss = np.sqrt(np.sum(d ** 2))
    perm_idx = np.array([rng.permutation(n) for _ in range(n_perm)])
    y_perm = is_case[perm_idx].astype(float)  # (n_perm, n)
    y_centered = y_perm - y_perm.mean(axis=1, keepdims=True)
    numer = y_centered @ d
    denom = np.sqrt(np.sum(y_centered ** 2, axis=1)) * d_ss
    return numer / denom


rng = np.random.default_rng(SEED)
results = []

for locus_code, (gene, fb_path) in LOCI.items():
    print(f"=== {locus_code} ({gene}) ===")
    dosage, group_per_sample, anc_codes_sorted = load_region_dosage(fb_path, fam_group, ANC_LABELS)
    target_idx = anc_codes_sorted.index([k for k, v in ANC_LABELS.items() if v == TARGET_ANC][0])
    amr_dosage = dosage[:, target_idx]

    keep = group_per_sample != None  # noqa: E711
    amr_dosage_k = amr_dosage[keep]
    is_case_k = (group_per_sample[keep] == "case").astype(int)
    n_case, n_control = is_case_k.sum(), len(is_case_k) - is_case_k.sum()
    print(f"  N={len(is_case_k)} (cases={n_case}, controls={n_control})")

    observed_beta = fit_logistic(amr_dosage_k, is_case_k)
    observed_or = np.exp(observed_beta)
    observed_r = np.corrcoef(amr_dosage_k, is_case_k)[0, 1]

    null_r = perm_correlations(amr_dosage_k, is_case_k, N_PERM, rng)
    emp_p = (np.sum(np.abs(null_r) >= np.abs(observed_r)) + 1) / (len(null_r) + 1)
    print(f"  Observed beta={observed_beta:.4f} OR={observed_or:.4f} r={observed_r:.4f}  Empirical P={emp_p:.4g} ({N_PERM:,} permutations)")

    results.append(dict(locus=locus_code, gene=gene, n=len(is_case_k), n_case=n_case, n_control=n_control,
                         observed_beta=observed_beta, observed_or=observed_or, observed_r=observed_r,
                         empirical_p=emp_p, n_permutations=N_PERM))


pd.DataFrame(results).to_csv(OUT, sep="	", index=False)
print("wrote", OUT)
