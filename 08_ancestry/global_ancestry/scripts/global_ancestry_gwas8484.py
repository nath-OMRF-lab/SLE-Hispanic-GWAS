#!/usr/bin/env python
"""Global ancestry of the 8,484 individuals of the five Hispanic/Latino cohorts from the ADMIXTURE runs.

Reads the ADMIXTURE runs written by run_admixture_array.sbatch for config/analysis_hisp_fullyuc_admixture.yml (study
individuals = cohort.keep, references = the >95%-pure HGDP/1kGP panel of reference.sample_map) and writes the tables below.

Runs used: unsupervised ADMIXTURE, K = 2 to 5, 10 replicates each; supervised ADMIXTURE, K = 3, 10 replicates, AMR / EUR /
AFR references fixed through the .pop file (EAS references not in the input).

Rules:
- K: fixed by design at K = 4 (--fixed-k 4, the default; one component per continental reference group). Without
  --fixed-k the K with the lowest 5-fold cross-validation error is used (CV is run on replicate 1 of each K only).
- Replicate: of the 10 replicates of a K (and of the supervised K = 3), the one with the highest log-likelihood.
- Components: each is assigned to the reference group with the highest mean in that group's reference individuals;
  components assigned to the same group are summed.
- Reference purity check: a reference individual is "pure" at a K when its own group's fraction is > 0.95.
Tests (study individuals only): Kruskal-Wallis of the AMR fraction across the five cohorts; case-control difference as
the OLS coefficient of case status with cohort as a fixed effect (and Mann-Whitney U per cohort); supervised versus
unsupervised (chosen K) agreement per individual: Pearson r, mean difference and mean absolute difference per group.

While any run used here is unfinished (no admixture.done) the script writes nothing and exits; with --provisional it
writes all files to --out-dir, marked PROVISIONAL.

Outputs (in --out-dir):
  cohort_global_ancestry.tsv                 per model (unsupervised K = 2..5, supervised K = 3): mean AMR / EUR / AFR /
                                             EAS per cohort, all, cases, controls
  global_ancestry_tests_gwas8484.tsv         cohort differences, case-control tests, supervised-unsupervised agreement
  global_ancestry_gwas8484_individuals.tsv   per-individual fractions (summed per group) of the 8,484 study individuals,
                                             every model; plus the raw components (K{k}_c{j})
  pure95_check_gwas8484.tsv                  per reference group: individuals in the panel, > 0.95 own ancestry
usage: python -X utf8 global_ancestry_gwas8484.py --work-dir DIR --cohort-eigenvec-dir DIR --out-dir DIR [--provisional]
  --work-dir             the ADMIXTURE working directory (holds config/analysis_hisp_fullyuc_admixture.yml and results_dir)
  --cohort-eigenvec-dir  the per-cohort PLINK .eigenvec files of the association analyses (FID IID in the first two
                         columns); they give the cohort of each study individual (file names in EIGC below)
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import yaml
from scipy import stats

CF = "config/analysis_hisp_fullyuc_admixture.yml"  # article run (full-YUC panel)
GROUPS = ["AMR", "EUR", "AFR", "EAS"]
COHORTS = ["LAMR", "MEX1", "MEX2", "CLM", "YUC"]
MAX_K_USED = 5  # K = 2 to 5 used

ap = argparse.ArgumentParser()
ap.add_argument("--provisional", action="store_true")
ap.add_argument("--out-dir", required=True)
ap.add_argument("--work-dir", default=".")
ap.add_argument("--cohort-eigenvec-dir", required=True)
ap.add_argument("--config", default=CF)
ap.add_argument("--fixed-k", type=int, default=4, help="use this K by design instead of the lowest-CV K")
ap.add_argument("--allow-missing", nargs="*", default=[], help="runs not finished at the cut-off, used as not done: mode:K:rep, e.g. unsupervised:4:3")
args = ap.parse_args()
CF = args.config
A = args.work_dir
unc = lambda p: p if os.path.isabs(p) else os.path.join(A, p)

cfg = yaml.safe_load(open(os.path.join(A, CF)))
R = os.path.join(A, cfg["results_dir"])
U, SV = cfg["admixture_unsupervised"], cfg["admixture_supervised"]
KS = list(range(U["min_k"], min(U["max_k"], MAX_K_USED) + 1))
SUPK, SUPG = SV["k"], SV["groups"]


def fam(p):
    return pd.read_csv(p, sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "phe"], dtype=str)


def read_run(mode, k, rep):
    d = os.path.join(R, f"admixture_{mode}", f"K{k}", f"rep{rep}")
    done = os.path.exists(os.path.join(d, "admixture.done"))
    cv = ll = np.nan
    if done:
        f = os.path.join(d, "cv_error.txt")
        m = re.search(r"CV error \(K=\d+\): ([\d.]+)", open(f).read()) if os.path.exists(f) else None
        cv = float(m.group(1)) if m else np.nan
        t = open(os.path.join(d, "loglik.txt")).read().split()
        ll = float(t[1]) if len(t) > 1 else np.nan
    return dict(mode=mode, K=k, rep=rep, done=done, cv=cv, loglik=ll, dir=d)


runs = pd.DataFrame([read_run("unsupervised", k, r) for k in KS for r in range(1, U["replicates"] + 1)]
                    + [read_run("supervised", SUPK, r) for r in range(1, SV["replicates"] + 1)])
# K = 4 replicate 10 (array task 6348380_29) was cancelled after 20.4 h without converging (author decision 2026-10-22):
# K = 4 uses the best of replicates 1-9. This is the only run allowed to lack admixture.done.
ALLOWED_MISSING = set()
ALLOWED_MISSING |= {(x.split(":")[0], int(x.split(":")[1]), int(x.split(":")[2])) for x in args.allow_missing}
runs["allowed_missing"] = [(m, k, r) in ALLOWED_MISSING and not d for m, k, r, d in zip(runs["mode"], runs.K, runs.rep, runs.done)]
missing = runs[~runs.done & ~runs.allowed_missing]
complete = missing.empty
MISSTXT = ", ".join(f"{r.mode[:3]} K{r.K}/rep{r.rep}" for r in missing.itertuples())
if not complete and not args.provisional:
    sys.exit(f"ADMIXTURE runs incomplete ({len(missing)} of {len(runs)} unfinished: {MISSTXT}). Nothing written; "
             "rerun when every run has admixture.done, or use --provisional.")
OUT = args.out_dir
os.makedirs(OUT, exist_ok=True)
TAG = "PROVISIONAL (runs incomplete) " if not complete else ""
if not complete:
    print(f"PENDING: {len(missing)} of {len(runs)} runs unfinished ({MISSTXT})")

un = runs[runs["mode"] == "unsupervised"]
cv = un[un.rep == 1].set_index("K")["cv"]
best_k = int(cv.dropna().idxmin())
if args.fixed_k:
    best_k = args.fixed_k   # K fixed by design (author, 2026-10-23)
sup_cv = runs[(runs["mode"] == "supervised") & (runs.rep == 1)]["cv"].iloc[0]

# ---- samples (unsupervised input; the supervised input is the same minus the EAS references)
smap = dict(l.split()[:2] for l in open(unc(cfg["reference"]["sample_map"])) if l.strip())
pop = {}
for f in glob.glob(os.path.join(os.path.dirname(unc(cfg["reference"]["sample_map"])), "*.samples.txt")):
    name = os.path.basename(f).split(".")[0]
    if "_" in name:
        continue
    for l in open(f):
        if l.strip():
            pop[l.split()[0]] = name
# cohort of each study individual: the per-cohort PCA files of the association analyses, from which cohort.keep was
# built (match on FID+IID, else on a unique IID)
EIG = os.path.join(args.cohort_eigenvec_dir, "")   # per-cohort PCA files of the association analyses (FID IID ...)
EIGC = {"CLM": "CLM_3pc", "LAMR": "LAMR_3pc", "MEX2": "MEX123_dedup_v2_3pc", "MEX1": "MEX_dedup_v2_3pc", "YUC": "Yuc_topmed_imputed_3pc"}
by_pair, by_iid = {}, {}
for c, f in EIGC.items():
    for l in open(EIG + f + ".eigenvec"):
        if l.startswith(("#", "FID")):
            continue
        fid, iid = l.split()[:2]
        by_pair[(fid, iid)] = c
        by_iid.setdefault(iid, set()).add(c)
study_fam = fam(unc(cfg["cohort"]["plink_prefix"]) + ".fam")
phe = dict(zip(zip(study_fam["fid"], study_fam["iid"]), study_fam["phe"]))  # FID+IID: some IIDs repeat across cohorts


def annotate(S):
    S["group"] = [smap.get(i, "study") for i in S["iid"]]
    S["population"] = [pop.get(i, "") if g != "study" else "" for i, g in zip(S["iid"], S["group"])]
    S["cohort"] = [(by_pair.get((f, i)) or ("/".join(sorted(by_iid.get(i, {"?"}))))) if g == "study" else ""
                   for f, i, g in zip(S["fid"], S["iid"], S["group"])]
    S["status"] = [{"2": "case", "1": "control"}.get(phe.get((f, i)), "") if g == "study" else ""
                   for f, i, g in zip(S["fid"], S["iid"], S["group"])]
    return S


S = annotate(fam(os.path.join(R, "pruned", "admixture_input.fam")))
S_sup = annotate(fam(os.path.join(R, "supervised_input", "supervised_input.fam")))
st = S[S.group == "study"]
assert len(st) == sum(1 for _ in open(unc(cfg["cohort"]["keep"]))), "study individuals != keep file"
assert set(st.cohort) <= set(COHORTS), f"unmapped or ambiguous cohorts: {set(st.cohort) - set(COHORTS)}"
assert set(S_sup.group) == set(SUPG) | {"study"} and (S_sup.group == "study").sum() == len(st)
popf = [l.strip() for l in open(os.path.join(R, "supervised_input", "supervised_input.pop"))]
assert len(popf) == len(S_sup) and all((p == "-") == (g == "study") and (p == "-" or p == g) for p, g in zip(popf, S_sup.group))


def fractions(mode, k):
    Sx = S if mode == "unsupervised" else S_sup
    grps = GROUPS if mode == "unsupervised" else SUPG
    sub = runs[(runs["mode"] == mode) & (runs.K == k) & runs.done]
    r = sub.sort_values("loglik", ascending=False).iloc[0]
    Q = np.loadtxt(os.path.join(r["dir"], f"k{k}.Q"))
    assert Q.shape == (len(Sx), k), (mode, k, Q.shape)
    refm = {g: Q[(Sx.group == g).values].mean(axis=0) for g in grps}
    assign = [max(grps, key=lambda g: refm[g][j]) for j in range(k)]
    if mode == "supervised":  # the supervised model must give every reference group a component
        assert set(assign) == set(grps), f"{mode} K = {k}: a reference group has no component ({assign})"
    elif k == best_k and set(assign) != set(grps):  # chosen K by CV without a component for some reference group
        NOCOMP.extend(sorted(set(grps) - set(assign)))
        print(f"WARNING: chosen unsupervised K = {k} gives no component to {sorted(set(grps) - set(assign))} ({assign})")
    F = Sx[["fid", "iid", "group", "population", "cohort", "status"]].copy()
    for g in GROUPS:
        F[g] = Q[:, [j for j in range(k) if assign[j] == g]].sum(axis=1)  # 0 when the group has no component
    comps = pd.DataFrame(Q, columns=[f"c{j + 1}" for j in range(k)])
    # display label of a component: every reference group whose mean is > 0.5 (e.g. "EUR+AFR" at K = 2)
    labels = ["+".join(sorted([g for g in grps if refm[g][j] > 0.5], key=lambda g: -refm[g][j])) or assign[j] for j in range(k)]
    popm = {p: Q[(Sx.population == p).values].mean(axis=0) for p in sorted(set(Sx.population) - {""})}
    info = dict(mode=mode, K=k, rep=int(r["rep"]), loglik=r["loglik"], n_reps_done=len(sub), assign=assign, labels=labels,
                popmeans="; ".join(f"component {j + 1}: " + ", ".join(f"{p} {popm[p][j]:.2f}" for p in popm if popm[p][j] >= 0.05)
                                   for j in range(k)),
                loglik_range=(sub.loglik.min(), sub.loglik.max()),
                assignment="; ".join(f"component {j + 1} -> {a} (reference means "
                                     + ", ".join(f"{g} {refm[g][j]:.3f}" for g in grps) + ")" for j, a in enumerate(assign)))
    return F, comps, info


NOCOMP = []
MODELS = [("unsupervised", k) for k in KS] + [("supervised", SUPK)]
mname = lambda m, k: f"{m} K={k}"
FR, CO, INFO = {}, {}, {}
for m, k in MODELS:
    if runs[(runs["mode"] == m) & (runs.K == k) & runs.done].empty:
        continue
    FR[(m, k)], CO[(m, k)], INFO[(m, k)] = fractions(m, k)
CH = ("unsupervised", best_k)
SUPM = ("supervised", SUPK)

# ---- per-cohort means
rows = []
for (m, k), Fk in FR.items():
    s = Fk[Fk.group == "study"]
    sets = [("All", s)] + [(c, s[s.cohort == c]) for c in COHORTS] + [("Cases", s[s.status == "case"]), ("Controls", s[s.status == "control"])]
    for lab, sub in sets:
        rows.append(dict(model=mname(m, k), K=k, chosen="yes" if (m, k) == CH else "", cohort=lab, n=len(sub),
                         cases=int((sub.status == "case").sum()), controls=int((sub.status == "control").sum()),
                         **{g: (f"{sub[g].mean():.3f}" if (m == "unsupervised" or g in SUPG) else "") for g in GROUPS},
                         AMR_sd=f"{sub['AMR'].std():.3f}", AMR_median=f"{sub['AMR'].median():.3f}",
                         AMR_min=f"{sub['AMR'].min():.3f}", AMR_max=f"{sub['AMR'].max():.3f}",
                         source=f"{TAG}{cfg['results_dir']}/admixture_{m}/K{k}/rep{INFO[(m, k)]['rep']}/k{k}.Q"))
COH = pd.DataFrame(rows)
COH.to_csv(os.path.join(OUT, "cohort_global_ancestry.tsv"), sep="\t", index=False, lineterminator="\n")

# ---- tests
T = []
addt = lambda **kw: T.append(kw)
for (m, k), Fk in FR.items():
    s = Fk[Fk.group == "study"].copy()
    s["case"] = (s.status == "case").astype(int)
    grps = GROUPS if m == "unsupervised" else SUPG
    for g in grps:
        if s[g].std() == 0:  # no component assigned to this group at this K
            continue
        h, p = stats.kruskal(*[s.loc[s.cohort == c, g] for c in COHORTS])
        addt(model=mname(m, k), test="cohort differences (Kruskal-Wallis, 5 cohorts)", group=g, subset="All", n=len(s),
             estimate=f"H = {h:.1f}", ci="", p=f"{p:.2e}")
        y, o = s.loc[s.cohort == "YUC", g], s.loc[s.cohort != "YUC", g]
        u, p = stats.mannwhitneyu(y, o)
        addt(model=mname(m, k), test="YUC vs other four cohorts (Mann-Whitney U)", group=g, subset="All", n=len(s),
             estimate=f"mean {y.mean():.3f} vs {o.mean():.3f}", ci="", p=f"{p:.2e}")
        fit = smf.ols(f"{g} ~ case + C(cohort)", data=s).fit()
        lo, hi = fit.conf_int().loc["case"]
        addt(model=mname(m, k), test="case - control difference, OLS with cohort fixed effect", group=g, subset="All",
             n=len(s), estimate=f"{fit.params['case']:+.4f}", ci=f"{lo:+.4f} to {hi:+.4f}", p=f"{fit.pvalues['case']:.2e}")
        for c in COHORTS:
            sc = s[s.cohort == c]
            a, b = sc.loc[sc.case == 1, g], sc.loc[sc.case == 0, g]
            u, p = stats.mannwhitneyu(a, b)
            addt(model=mname(m, k), test="cases vs controls within cohort (Mann-Whitney U)", group=g, subset=c,
                 n=len(sc), estimate=f"mean {a.mean():.3f} vs {b.mean():.3f} ({a.mean() - b.mean():+.3f})", ci="", p=f"{p:.2e}")
if CH in FR and SUPM in FR:
    a = FR[SUPM][FR[SUPM].group == "study"].set_index(["fid", "iid"])
    b = FR[CH][FR[CH].group == "study"].set_index(["fid", "iid"]).loc[a.index]
    for g in SUPG:
        r, p = stats.pearsonr(a[g], b[g])
        d = a[g] - b[g]
        addt(model=f"{mname(*SUPM)} vs {mname(*CH)}", test="per-individual agreement (Pearson r; mean and mean absolute "
             "difference, supervised minus unsupervised)", group=g, subset="All", n=len(a),
             estimate=f"r = {r:.4f}; mean diff {d.mean():+.4f}; mean |diff| {d.abs().mean():.4f}; max |diff| {d.abs().max():.4f}",
             ci="", p=f"{p:.2e}")
    for c in COHORTS:
        ia = a[a.cohort == c]
        ib = b.loc[ia.index]
        addt(model=f"{mname(*SUPM)} vs {mname(*CH)}", test="per-cohort mean AMR, supervised vs unsupervised", group="AMR",
             subset=c, n=len(ia), estimate=f"{ia.AMR.mean():.3f} vs {ib.AMR.mean():.3f} ({ia.AMR.mean() - ib.AMR.mean():+.3f})",
             ci="", p="")
if CH in FR:  # raw component means per cohort at the chosen K (components sharing a group are shown separately)
    s = FR[CH].group == "study"
    Cs = CO[CH][s.values].reset_index(drop=True)
    coh_ = FR[CH][s].cohort.reset_index(drop=True)
    for j, cname in enumerate(Cs.columns):
        lab = INFO[CH]["labels"][j]
        top = re.search(rf"component {j + 1}: ([^;]+)", INFO[CH]["popmeans"]).group(1)
        addt(model=mname(*CH), test=f"mean of component {j + 1} ({lab}; reference means {top})", group=lab, subset="per cohort",
             n=len(Cs), estimate="; ".join(f"{c} {Cs.loc[coh_ == c, cname].mean():.3f}" for c in COHORTS), ci="", p="")
TESTS = pd.DataFrame(T)
TESTS.to_csv(os.path.join(OUT, "global_ancestry_tests_gwas8484.tsv"), sep="\t", index=False, lineterminator="\n")

# ---- per-individual (study only): summed groups for every model + raw components
IND = st[["fid", "iid", "cohort", "status"]].reset_index(drop=True).copy()
for (m, k), Fk in FR.items():
    s = Fk[Fk.group == "study"].reset_index(drop=True)
    assert (s.iid.values == IND.iid.values).all()
    pre = f"K{k}" if m == "unsupervised" else f"SUP{k}"
    for g in (GROUPS if m == "unsupervised" else SUPG):
        IND[f"{pre}_{g}"] = s[g].round(5)
    cs = CO[(m, k)][(Fk.group == "study").values].reset_index(drop=True)
    for j, cname in enumerate(cs.columns):
        IND[f"{pre}_{cname}_{INFO[(m, k)]['labels'][j]}"] = cs[cname].round(5)
IND.to_csv(os.path.join(OUT, "global_ancestry_gwas8484_individuals.tsv"), sep="\t", index=False, lineterminator="\n")

# ---- reference purity per model
pr = []
for (m, k), Fk in FR.items():
    for g in (GROUPS if m == "unsupervised" else SUPG):
        ref = Fk[Fk.group == g]
        own = ref[g]
        pr.append(dict(model=mname(m, k), chosen="yes" if (m, k) == CH else "", group=g, in_panel=len(ref),
                       own_gt_0_95=int((own > 0.95).sum()), would_leave=int((own <= 0.95).sum()),
                       min_own=f"{own.min():.4f}", median_own=f"{own.median():.4f}",
                       leaving_ids=",".join(f"{i}({p}:{o:.3f})" for i, p, o in zip(ref.iid, ref.population, own) if o <= 0.95)))
pd.DataFrame(pr).to_csv(os.path.join(OUT, "pure95_check_gwas8484.tsv"), sep="\t", index=False, lineterminator="\n")

print(f"{TAG}runs: {int(runs.done.sum())}/{len(runs)} done; CV:", {k: (None if np.isnan(v) else v) for k, v in cv.items()},
      "best K", best_k, "| supervised CV", sup_cv)
for inf in INFO.values():
    print(mname(inf["mode"], inf["K"]), "rep", inf["rep"], "|", inf["labels"], "|", inf["popmeans"])
print(COH[["model", "cohort", "n", "AMR", "EUR", "AFR", "EAS", "AMR_sd"]].to_string(index=False))
print(TESTS[TESTS.test.str.contains("OLS|agreement|Kruskal")].to_string(index=False))
print(pd.DataFrame(pr)[["model", "group", "in_panel", "own_gt_0_95", "would_leave", "min_own"]].to_string(index=False))
print("wrote", OUT)
