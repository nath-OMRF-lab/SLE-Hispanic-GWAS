#!/usr/bin/env python
"""Local ancestry at all loci of the 107-locus set (the HLA locus Loc-46 not tested; 106 tested), AMR vs EUR haplotypes
(Results, Figure 3, Supplementary Figure S4 / Table ST10).

For each locus, the Tractor local-ancestry haplotype counts (0/1/2 copies of AMR, EUR) are taken at the lead-SNP position
(locus_master.tsv lead_snp), or at the nearest Tractor marker within +/-25 kb when the lead SNP itself is absent
(extract_la110.sbatch). Models (logistic, 10 PCs), as in S4:
  per ancestry k:  SLE ~ hap_k + PC1..10                 -> OR per copy of k ancestry at the locus
  joint:           SLE ~ hap_AMR + hap_EUR + PC1..10     -> AMR vs EUR haplotype OR = exp(b_AMR - b_EUR), Wald P (full cov)
Classification by the joint AMR-vs-EUR test, Bonferroni over the loci tested (0.05 / n):
  AMR-risk: P < Bonferroni and OR > 1 (Indigenous American haplotypes carry higher risk); EUR-risk: P < Bonferroni and
  OR < 1; suggestive AMR / EUR: P < 0.05 only; no difference: P >= 0.05. MHC loci (chr6 25-34 Mb) were left out of the
  local-ancestry inference by design and are listed as not tested.
Inputs: $LA_RESULTS_DIR/{leadsnp_extract/la110, tractor_gwas_multiway (phenotype, PCs written by the chr16 multiway scan)},
        config/la107_targets.tsv (locus -> lead SNP, position, source run: windows, wc1116, wc6, rest110) and
        $LOCUS_MASTER (locus table of the 107 loci; columns code, known_novel).
Output: <out dir>/local_ancestry_110loci.tsv and local_ancestry_110loci.xlsx
  LA_RESULTS_DIR=... LOCUS_MASTER=path/to/locus_master.tsv python -I -X utf8 la_110loci.py <out dir> [--partial]
  (--partial: skip loci whose extract is not there yet)
"""
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.environ["LA_RESULTS_DIR"]
X = f"{R}/leadsnp_extract/la110"
TARGETS = os.environ.get("LA_TARGETS", os.path.join(HERE, "..", "config", "la107_targets.tsv"))
MASTER = os.environ["LOCUS_MASTER"]
OUT = os.path.abspath(sys.argv[1])
PARTIAL = "--partial" in sys.argv
os.makedirs(OUT, exist_ok=True)

EXACT = set()


def norm_id(c):
    """Tractor sample columns are 'IID_IID' (the ID written twice); IIDs can themselves contain '_'."""
    if c in EXACT:
        return c
    n = len(c); h = (n - 1) // 2
    return c[:h] if n % 2 == 1 and c[h] == "_" and c[:h] == c[h + 1:] else c


def wald_diff(fit, a, b):
    V = fit.cov_params(); d = fit.params[a] - fit.params[b]
    se = np.sqrt(V.loc[a, a] + V.loc[b, b] - 2 * V.loc[a, b])
    return d, se, chi2.sf((d / se) ** 2, 1)


phe = pd.read_csv(f"{R}/tractor_gwas_multiway/chr16.multiway.gwas.tsv.phenotype.tsv", sep="\t").set_index("sample_id")["y"]
EXACT.update(phe.index)
pcs = pd.read_csv(f"{R}/tractor_gwas_multiway/chr16.multiway.gwas.tsv.pca.tsv", sep="\t").set_index("sample_id")
PC = list(pcs.columns)
assert len(PC) == 10, PC
targets = pd.read_csv(TARGETS, sep="\t")
master = pd.read_csv(MASTER, sep="\t").set_index("code")
assert len(targets) == 107 and set(targets["code"]) == set(master.index)
cache = {}


def hap(src, chrom, a):
    k = (src, chrom, a)
    if k not in cache:
        cache[k] = pd.read_csv(f"{X}/{src}.chr{chrom}.anc{a}.hapcount.txt", sep="\t")
    return cache[k]


rows = []
for _, t in targets.iterrows():
    r = {"code": t["code"], "label": t["label"], "known_novel": master.loc[t["code"], "known_novel"], "chr": t["chr"],
         "lead_snp": t["lead_snp"], "lead_pos": int(t["pos"]), "source": t["source"]}
    if t["source"] == "excluded_MHC":
        rows.append({**r, "class": "not tested (MHC)"}); continue
    f0 = f"{X}/{t['source']}.chr{t['chr']}.anc0.hapcount.txt"
    if not os.path.exists(f0):
        assert PARTIAL, f0
        rows.append({**r, "class": "pending"}); continue
    h0 = hap(t["source"], t["chr"], 0)
    if h0.empty or (h0["POS"] - t["pos"]).abs().min() > 25000:
        rows.append({**r, "class": "not tested (no marker within 25 kb)"}); continue
    i = (h0["POS"] - t["pos"]).abs().idxmin()
    mpos, mid = int(h0.loc[i, "POS"]), h0.loc[i, "ID"]
    vec = {}
    for a, k in ((0, "AMR"), (1, "EUR")):
        h = hap(t["source"], t["chr"], a)
        v = h[h["POS"] == mpos].iloc[0].iloc[5:].astype(float); v.index = [norm_id(c) for c in v.index]
        vec[f"hap_{k}"] = v
    base = pd.DataFrame(vec).join(phe, how="inner").join(pcs, how="inner").dropna()
    assert len(base) == 8484, (t["code"], len(base))
    y = base["y"]
    r.update({"la_marker": mid, "la_pos": mpos, "la_dist_bp": mpos - int(t["pos"]), "n": len(base), "cases": int(y.sum())})
    for k in ("AMR", "EUR"):
        f1 = sm.Logit(y, sm.add_constant(base[[f"hap_{k}"] + PC])).fit(disp=0)
        b, se = f1.params[f"hap_{k}"], f1.bse[f"hap_{k}"]
        r.update({f"LA_{k}_OR": np.exp(b), f"LA_{k}_lo": np.exp(b - 1.96 * se), f"LA_{k}_hi": np.exp(b + 1.96 * se),
                  f"LA_{k}_P": f1.pvalues[f"hap_{k}"], f"{k}_hap_freq": base[f"hap_{k}"].mean() / 2})
    fj = sm.Logit(y, sm.add_constant(base[["hap_AMR", "hap_EUR"] + PC])).fit(disp=0)
    d, se, p = wald_diff(fj, "hap_AMR", "hap_EUR")
    r.update({"LA_AMRvsEUR_OR": np.exp(d), "LA_AMRvsEUR_lo": np.exp(d - 1.96 * se), "LA_AMRvsEUR_hi": np.exp(d + 1.96 * se),
              "LA_AMRvsEUR_P": p})
    rows.append(r)

D = pd.DataFrame(rows)
tested = D["LA_AMRvsEUR_P"].notna()
N = int(tested.sum())
BONF = 0.05 / N
D["bonferroni_0.05/n"] = BONF


def klass(r):
    if pd.isna(r.get("LA_AMRvsEUR_P")):
        return r["class"]
    up = r["LA_AMRvsEUR_OR"] > 1
    if r["LA_AMRvsEUR_P"] < BONF:
        return "AMR-risk" if up else "EUR-risk"
    if r["LA_AMRvsEUR_P"] < 0.05:
        return "suggestive AMR" if up else "suggestive EUR"
    return "no difference"


D["class"] = D.apply(klass, axis=1)
D = D.sort_values(["chr", "lead_pos"])
D.to_csv(os.path.join(OUT, "local_ancestry_110loci.tsv"), sep="\t", index=False, lineterminator="\n")

# ---------------------------------------------------------------- Excel
COLS = [("code", "Locus"), ("label", "Label"), ("known_novel", "Known / novel"), ("chr", "Chr"), ("lead_snp", "Lead SNP"),
        ("lead_pos", "Lead SNP position (GRCh37)"), ("la_marker", "Local-ancestry marker"), ("la_dist_bp", "Distance (bp)"),
        ("AMR_hap_freq", "AMR haplotype frequency"), ("EUR_hap_freq", "EUR haplotype frequency"),
        ("LA_AMR_OR", "AMR OR per copy"), ("LA_AMR_P", "AMR P"), ("LA_EUR_OR", "EUR OR per copy"), ("LA_EUR_P", "EUR P"),
        ("LA_AMRvsEUR_OR", "AMR vs EUR OR"), ("LA_AMRvsEUR_lo", "95% CI low"), ("LA_AMRvsEUR_hi", "95% CI high"),
        ("LA_AMRvsEUR_P", "AMR vs EUR P (Wald)"), ("class", "Class"), ("source", "Local-ancestry run")]
FILL = {"AMR-risk": "F4B183", "EUR-risk": "9DC3E6", "suggestive AMR": "FBE5D6", "suggestive EUR": "DEEBF7"}
wb = Workbook()
ov = wb.active; ov.title = "Overview"
cnt = D["class"].value_counts()
lines = [
    f"Local ancestry at the {len(D)} SLE loci: Indigenous American (AMR) vs European (EUR) haplotypes",
    "",
    f"Individuals: {int(D['n'].dropna().iloc[0]):,} ({int(D['cases'].dropna().iloc[0]):,} cases); loci tested: {N} of {len(D)}; "
    f"Bonferroni threshold 0.05/{N} = {BONF:.1e}.",
    "Haplotype counts (0, 1, 2 copies of AMR or EUR ancestry) from RFMix v2 three-way (AMR, EUR, AFR) local ancestry and "
    "Tractor on the full-YUC panel, at the lead SNP or the nearest marker within 25 kb.",
    "Models: logistic regression with 10 principal components; per ancestry SLE ~ hap_k + PCs; joint SLE ~ hap_AMR + "
    "hap_EUR + PCs with the AMR vs EUR OR = exp(b_AMR - b_EUR) and its Wald test (same as Supplementary Figure S4 / ST10).",
    "Class: AMR-risk / EUR-risk = Bonferroni-significant with higher risk on AMR / EUR haplotypes; suggestive = P < 0.05 "
    "only; no difference = P >= 0.05; the HLA locus Loc-46 was not tested; Loc-45 (chr6 28.9 Mb, extended MHC) was tested from the RFMix window of Loc-47.",
    "",
    "Class counts:"] + [f"  {k}: {v}" for k, v in cnt.items()]
for i, s in enumerate(lines, 1):
    ov.cell(i, 1, s).font = Font(bold=(i == 1), size=13 if i == 1 else 11)
ov.column_dimensions["A"].width = 140

ws = wb.create_sheet("Loci")
for j, (_, h) in enumerate(COLS, 1):
    c = ws.cell(1, j, h); c.font = Font(bold=True); c.alignment = Alignment(wrap_text=True, vertical="bottom")
for i, (_, r) in enumerate(D.iterrows(), 2):
    for j, (k, _) in enumerate(COLS, 1):
        v = r.get(k)
        if isinstance(v, float) and np.isnan(v):
            v = None
        c = ws.cell(i, j, v.item() if hasattr(v, "item") else v)
        if k.endswith("_P"):
            c.number_format = "0.0E+00"
        elif k.endswith(("_OR", "_lo", "_hi", "_freq")):
            c.number_format = "0.000"
    if r["class"] in FILL:
        for j in range(1, len(COLS) + 1):
            ws.cell(i, j).fill = PatternFill("solid", fgColor=FILL[r["class"]])
for j, w in enumerate([8, 22, 8, 5, 12, 12, 18, 9, 10, 10, 9, 9, 9, 9, 9, 9, 9, 10, 16, 10], 1):
    ws.column_dimensions[get_column_letter(j)].width = w
ws.freeze_panes = "C2"

wb.save(os.path.join(OUT, "local_ancestry_110loci.xlsx"))
print(f"tested {N}; Bonferroni {BONF:.2e}")
print(cnt.to_string())
