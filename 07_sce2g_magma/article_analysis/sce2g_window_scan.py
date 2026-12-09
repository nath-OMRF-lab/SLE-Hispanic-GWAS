"""sc-E2G window scan over our loci outside the HLA region: best enhancer-gene link around each lead SNP, in shrinking windows.

python -I sce2g_window_scan.py <out dir> <locus_master.tsv> <sce2g dir> <gene prioritization xlsx (ST16)>
Loci: locus_master.tsv (107 loci, lead SNP = lead_snp / lead_snp_pos, GRCh37), less the HLA locus (lead SNP in the HLA
region = the Loc-46 locus region, chr6 29.24-33.86 Mb; chr6 29.24-33.86 Mb): 106 loci. sc-E2G: the 31 immune cell types (PBMC + bone
marrow) of <sce2g dir> (manifest.json + one file per cell type, from ../data_prep/build_sce2g_pack.py; scE2G_multiome, E2G.Score.qnorm >= 0.177, GRCh37); islet sets are left out.
Rounds: window = lead SNP +/- 250, 200, 150, 100, 50 kb. Per round, locus and cell type: the element-gene link with the highest
E2G score among elements overlapping the window, leaving out self-promoter links (an element that is the gene's own promoter).
Best gene of a locus = gene of the highest-scoring link over all 31 cell types (ties: higher ABC, then gene name).
Per locus and round also the mean and median E2G score over the cell types with a link in the window.
Cell-type statistics per round, across the 106 loci (BH-FDR over the 31 cell types):
  - permutation (enrichment): the cell type's mean best score over the 106 windows (0 = no link) vs 2,000 sets of random
    windows of the same size, one per locus on the same chromosome, more than 1 Mb from any of the 107 loci and outside the
    MHC (5-kb bins; this keeps each cell type's own link density in the null);
  - specificity permutation: the cell type's fold enrichment (observed / random mean) minus the mean fold of all 31 cell types,
    against the same quantity in each random set (is this cell type more enriched than the average cell type?).
    Significant cell type = specificity q < 0.05.
Writes sce2g_window_scan.xlsx and plot_data.js (for render_plots.py).
"""
import json, os, sys

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
MASTER = sys.argv[2]   # locus table: code, label, known_novel, chr, start, end, lead_snp, lead_snp_pos, nearest_pc_gene
SCE2G = sys.argv[3]    # folder with manifest.json and the per-cell-type scE2G link files
COLOC = sys.argv[4]    # gene prioritization workbook (Supplementary Table ST16), sheet 'Table 3 - All 107 Loci'
ROUNDS = [250, 200, 150, 100, 50]   # kb each side of the lead SNP; article: 250, 200, 150, 100, 50 kb


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


loci = pd.read_csv(MASTER, sep="\t")
loci["chr"] = loci["chr"].astype(str)
MHC_START, MHC_END = 29_244_219, 33_855_604   # GRCh37: the HLA locus region (Loc-46, locus_master start-end; 2026-11-04,
# was chr6 25-34 Mb); loci with the lead SNP here are left out (Loc-46 only), and no random window is drawn here
all_loci = loci.copy()   # every locus, for the 1-Mb exclusion of random windows
in_mhc = (loci["chr"] == "6") & loci["lead_snp_pos"].between(MHC_START, MHC_END)
EXCL = list(loci.loc[in_mhc, "code"])
loci = loci[~in_mhc].reset_index(drop=True)
NL = len(loci)
assert NL == 106 and EXCL == ["Loc-46"], (NL, EXCL)
man = json.load(open(f"{SCE2G}/manifest.json"))
cts = [c for c in man["cell_types"] if c["group"] in ("PBMC", "Bone marrow")]
links = []
for c in cts:
    d = pd.read_csv(f"{SCE2G}/{c['file']}", sep="\t", comment="#",
                    usecols=["chr", "start", "end", "class", "gene", "tss", "self_promoter", "e2g", "abc"])
    d = d[d["self_promoter"] == 0]
    d["chr"] = d["chr"].str.replace("chr", "")
    d["cell_type"] = c["id"]
    links.append(d)
links = pd.concat(links, ignore_index=True)
CT = [c["id"] for c in cts]
LAB = {c["id"]: c["label"] for c in cts}
LIN = {c["id"]: c.get("lineage", "") for c in cts}
print(f"{len(CT)} cell types, {len(links):,} enhancer-gene links (self-promoter links left out)", flush=True)

by_chr = {k: g for k, g in links.groupby("chr")}

# ---- null: binned best score per cell type, random windows matched on chromosome ----
BIN, NPERM, GAP = 5000, 2000, 1_000_000   # article: 5-kb bins, B = 2,000 random sets, > 1 Mb from any locus
rng = np.random.default_rng(20261102)     # article: seed 20261102
nb = {c: int(g["end"].max() // BIN) + 2 for c, g in by_chr.items()}
binned = {}
for (c, t), g in links.groupby(["chr", "cell_type"]):
    a = np.zeros(nb[c])
    for s0, e0, v in zip(g["start"] // BIN, g["end"] // BIN, g["e2g"]):
        a[s0:e0 + 1] = np.maximum(a[s0:e0 + 1], v)
    binned[(c, t)] = a
allowed = {}
for c in nb:
    ok = np.ones(nb[c], bool)
    ok[: int(by_chr[c]["start"].min() // BIN)] = False
    for _, L in all_loci[all_loci["chr"] == c].iterrows():
        ok[max(0, (L["start"] - GAP) // BIN): (L["end"] + GAP) // BIN + 1] = False
    if c == "6":
        ok[MHC_START // BIN: MHC_END // BIN + 1] = False
    allowed[c] = np.flatnonzero(ok)
obs_bin = np.array([int(p) // BIN for p in loci["lead_snp_pos"]])
rand_bin = np.stack([rng.choice(allowed[c], NPERM) for c in loci["chr"]])   # loci x permutations
best_rows, ct_rows, detail = [], [], []
for W in ROUNDS:
    w = W * 1000
    score = pd.DataFrame(0.0, index=loci["code"], columns=CT)
    winners = pd.DataFrame(False, index=loci["code"], columns=CT)
    for _, L in loci.iterrows():
        g = by_chr.get(L["chr"], pd.DataFrame())
        x = g[(g["end"] >= L["lead_snp_pos"] - w) & (g["start"] <= L["lead_snp_pos"] + w)] if len(g) else g
        if not len(x):
            best_rows.append({"round_kb": W, "code": L["code"], "gene": "", "e2g": np.nan, "ct_mean": np.nan,
                              "ct_median": np.nan, "n_ct_any": 0})
            continue
        x = x.sort_values(["e2g", "abc", "gene"], ascending=[False, False, True])
        top_ct = x.drop_duplicates("cell_type")   # best link per cell type
        for _, r in top_ct.iterrows():
            score.at[L["code"], r["cell_type"]] = r["e2g"]
            detail.append({"Round (± kb)": W, "Locus": L["label"], "Cell type": LAB[r["cell_type"]], "Best gene": r["gene"],
                           "E2G score": r["e2g"], "ABC": r["abc"],
                           "Element (GRCh37)": f"{L['chr']}:{r['start']:,}-{r['end']:,}", "Element class": r["class"]})
        b = x.iloc[0]
        tied = top_ct[top_ct["e2g"] == b["e2g"]]["cell_type"]
        winners.loc[L["code"], list(tied)] = True
        mid = (b["start"] + b["end"]) // 2
        best_rows.append({"round_kb": W, "code": L["code"], "gene": b["gene"], "e2g": b["e2g"], "abc": b["abc"],
                          "cell_type": "; ".join(LAB[t] for t in tied), "element": f"{L['chr']}:{b['start']:,}-{b['end']:,}",
                          "class": b["class"], "dist_kb": round((mid - L["lead_snp_pos"]) / 1000, 1),
                          "n_ct_same_gene": int((top_ct["gene"] == b["gene"]).sum()), "n_ct_any": len(top_ct),
                          "ct_mean": top_ct["e2g"].mean(), "ct_median": top_ct["e2g"].median()})
    rows, NM, OBS = [], {}, {}
    half = W * 1000 // BIN
    for c in CT:
        obs, null = np.zeros(len(loci)), np.zeros((len(loci), NPERM))
        for i, ch in enumerate(loci["chr"]):
            a = binned.get((ch, c))
            if a is None:
                continue
            f = maximum_filter1d(a, size=2 * half + 1, mode="constant")
            obs[i] = f[min(obs_bin[i], len(f) - 1)]
            null[i] = f[rand_bin[i]]
        nm = null.mean(axis=0)
        p_w = (1 + int((nm >= obs.mean()).sum())) / (1 + NPERM)
        NM[c], OBS[c] = nm, obs.mean()
        a = int(winners[c].sum())
        rows.append({"Round (± kb)": W, "Cell type": LAB[c], "id": c, "Lineage": LIN[c],
                     "Loci with a link": int((score[c] > 0).sum()), "Loci where it has the best link": a,
                     "Mean best score per locus": score[c].mean(), "Median best score per locus": score[c].median(),
                     "Median (loci with a link)": score[c][score[c] > 0].median(),
                     "Observed mean best score (binned)": obs.mean(),
                     "Mean best score, random windows": float(nm.mean()), "SD, random windows": float(nm.std(ddof=1)),
                     "Random windows 2.5%": float(np.percentile(nm, 2.5)), "Random windows 97.5%": float(np.percentile(nm, 97.5)),
                     "Random sets >= observed": int((nm >= obs.mean()).sum()), "Fold vs random": obs.mean() / nm.mean(),
                     "Permutation P (vs random windows)": p_w})
    r = pd.DataFrame(rows)
    fo = np.array([OBS[c] / NM[c].mean() for c in CT])
    fp = np.stack([NM[c] / NM[c].mean() for c in CT])           # cell types x permutations
    t_obs, t_perm = fo - fo.mean(), fp - fp.mean(axis=0)
    r["Fold minus mean fold of all cell types"] = t_obs
    r["Specificity: random sets >= observed"] = [int((t_perm[i] >= t_obs[i]).sum()) for i in range(len(CT))]
    r["Specificity P (vs other cell types)"] = [(1 + int((t_perm[i] >= t_obs[i]).sum())) / (1 + NPERM) for i in range(len(CT))]
    r["Specificity q (BH)"] = bh(r["Specificity P (vs other cell types)"])
    r["Permutation q (BH)"] = bh(r["Permutation P (vs random windows)"])
    r["Significant (q < 0.05)"] = np.where(r["Specificity q (BH)"] < 0.05, "yes", "")
    ct_rows.append(r)
    print(f"±{W} kb: loci with any link {int((score > 0).any(axis=1).sum())}; significant cell types "
          f"{(r['Significant (q < 0.05)'] != '').sum()}", flush=True)
ct = pd.concat(ct_rows, ignore_index=True)
best = pd.DataFrame(best_rows)

# ---- Best gene per round (wide) ----
wide = loci[["code", "label", "known_novel", "chr", "lead_snp", "lead_snp_pos", "nearest_pc_gene"]].rename(columns={
    "code": "Code", "label": "Locus", "known_novel": "Known/novel", "chr": "Chr", "lead_snp": "Lead SNP",
    "lead_snp_pos": "Lead SNP pos (GRCh37)", "nearest_pc_gene": "Nearest protein-coding gene"})
for W in ROUNDS:
    b = best[best["round_kb"] == W].set_index("code")
    for k, h in [("gene", "best gene"), ("e2g", "E2G score"), ("cell_type", "cell type(s)"), ("element", "element"),
                 ("class", "element class"), ("dist_kb", "element - lead SNP (kb)"), ("n_ct_same_gene", "cell types with this gene"),
                 ("ct_mean", "mean E2G (cell types with a link)"), ("ct_median", "median E2G (cell types with a link)")]:
        wide[f"±{W} kb: {h}"] = wide["Code"].map(b[k]) if k in b else ""
g = wide[[f"±{W} kb: best gene" for W in ROUNDS]].fillna("")
sc = wide[[f"±{W} kb: E2G score" for W in ROUNDS]].astype(float)


def consensus(i):
    """Most consistent best gene over the windows: best in the most windows; ties -> higher mean E2G score in those
    windows, then the gene of the larger window."""
    gl = list(g.loc[i]); cand = {x for x in gl if x}
    if not cand:
        return "", 0
    key = lambda x: (gl.count(x), np.nanmean([sc.loc[i].iloc[k] for k, y in enumerate(gl) if y == x]),
                     -min(k for k, y in enumerate(gl) if y == x))
    top = max(cand, key=key)
    return top, gl.count(top)


cons = [consensus(i) for i in wide.index]
wide["Consensus best gene (most windows)"] = [x[0] for x in cons]
wide["Windows where the consensus gene is best (of 5)"] = [x[1] for x in cons]
wide["Consensus gene = nearest protein-coding gene"] = np.where(
    wide["Consensus best gene (most windows)"] == wide["Nearest protein-coding gene"], "yes", "no")
# COLOC gene of each locus (gene prioritization table, sheet 'Table 3 - All 110 Loci'), for the comparison in the text
_raw = pd.read_excel(COLOC, sheet_name="Table 3 - All 107 Loci", header=None)
_h = _raw.index[_raw[0] == "Locus Code"][0]
_cl = _raw.iloc[_h + 1:].set_axis(list(_raw.iloc[_h]), axis=1)
_cl = _cl[_cl["Locus Code"].astype(str).str.startswith("Loc-")].set_index("Locus Code")["COLOC Gene (H4)"]
_cl = _cl.map(lambda v: "" if pd.isna(v) or str(v) in ("", "--", "None") else str(v))
wide["COLOC gene (H4)"] = wide["Code"].map(_cl).fillna("")
wide["Consensus gene = COLOC gene"] = np.where(
    (wide["COLOC gene (H4)"] != "")
    & (wide["COLOC gene (H4)"].str.replace(r" \(.*$", "", regex=True) == wide["Consensus best gene (most windows)"]), "yes", "")
wide["Distinct best genes over rounds"] = g.apply(lambda r: len(set(r)), axis=1)   # a window with no link counts as a change
wide["Same best gene in all rounds"] = np.where(wide["Distinct best genes over rounds"] == 1, "yes", "no")
wide["Best gene = nearest protein-coding gene (±250 kb)"] = np.where(
    wide[f"±{ROUNDS[0]} kb: best gene"] == wide["Nearest protein-coding gene"], "yes", "no")

summ = []
for W in ROUNDS:
    gg = wide[f"±{W} kb: best gene"].fillna("")
    summ.append({"Round (± kb)": W, "Loci with a best gene": int((gg != "").sum()),
                 "Same gene as ±250 kb": int(((gg == wide[f"±{ROUNDS[0]} kb: best gene"]) & (gg != "")).sum()),
                 "Same gene as the consensus gene": int(((gg == wide["Consensus best gene (most windows)"]) & (gg != "")).sum()),
                 "Changed from the previous round": int(0 if W == ROUNDS[0] else
                                                        ((gg != wide[f"±{W + 50} kb: best gene"].fillna("")) & (gg != "")).sum()),
                 "Best gene = nearest protein-coding gene": int((gg == wide["Nearest protein-coding gene"]).sum()),
                 "Significant cell types (specificity q < 0.05)": int((ct[ct["Round (± kb)"] == W]["Significant (q < 0.05)"] != "").sum()),
                 "Which": ", ".join(ct[(ct["Round (± kb)"] == W) & (ct["Significant (q < 0.05)"] != "")]["Cell type"])})
summ = pd.DataFrame(summ)

overview = pd.DataFrame({f"sc-E2G window scan over {NL} SLE loci": [
    f"Loci: the {len(loci) + len(EXCL)} loci of the article (locus_master.tsv) less the {len(EXCL)} with the lead SNP in the HLA region (chr6 29.24-33.86 Mb; "
    f"{', '.join(EXCL)}): {NL} loci; window centred on the lead SNP (GRCh37).",
    "sc-E2G: scE2G_multiome predictions (Sheth, Qiu et al., Engreitz lab), 31 immune cell types (9 PBMC, 22 bone marrow), "
    "links with E2G score (qnorm) >= 0.177, GRCh37; self-promoter links left out.",
    "Rounds: lead SNP ± 250, 200, 150, 100 and 50 kb. An element counts when it overlaps the window; its target gene may lie outside.",
    "Best gene per locus and round: target gene of the highest E2G link over all 31 cell types (ties: higher ABC score). "
    "Consensus gene: the gene that is best in the most windows (ties: higher mean E2G score, then the larger window); in "
    "'Best gene per round' a best gene in red differs from the consensus gene. Mean / median E2G: over the cell types with a "
    "link in the window (each cell type's best link).",
    f"Cell-type tests per round over the {NL} loci, BH-FDR over 31 cell types: fold enrichment = the cell type's mean best score "
    f"over the {NL} windows / its mean over 2,000 sets of random windows of the same size on the same chromosomes, more than 1 Mb "
    f"from any of the {len(loci)} loci and outside the MHC; specificity permutation test: fold minus the mean fold of the 31 cell types, "
    "against the same quantity in each random set. 'Significant' = specificity q < 0.05.",
    "Sheets: Best gene per round; Cell types by window (per cell type and window: the genes and loci where it holds the "
    "best link, mean and highest E2G score with gene and locus, and the test statistics); Stats ±250 kb ... Stats ±50 kb (every statistic of the cell-type tests in that window, "
    "with how each was computed); Cell types per round (all windows stacked); Cell type q matrix; Detail (best link per "
    "locus, cell type and round).",
    "Script: 07_sce2g_magma/article_analysis/sce2g_window_scan.py. 2 November 2026."]})
qmat = ct.pivot(index="Cell type", columns="Round (± kb)", values="Specificity q (BH)")[ROUNDS]
qmat.columns = [f"Specificity q, ±{W} kb" for W in ROUNDS]
qm = qmat.reset_index()

# ---- Cell types by window: one row per cell type, one block of columns per window ----
DET = pd.DataFrame(detail)
CODE_OF = dict(zip(loci["label"], loci["code"]))
CTW_COLS = ["Genes where it holds the best link (locus)", "Mean best score per locus", "Highest E2G score (gene, locus)",
            "Loci with a link", "Loci where it has the best link", "Fold vs random", "Specificity q (BH)",
            "Significant (q < 0.05)"]
ctw = pd.DataFrame({"Cell type": [LAB[c] for c in CT], "Lineage": [LIN[c] for c in CT]})
for W in ROUNDS:
    bw = best[(best["round_kb"] == W) & (best["gene"] != "")]
    sw = ct[ct["Round (± kb)"] == W].set_index("Cell type")
    dw = DET[DET["Round (± kb)"] == W]
    won, top = [], []
    for c in CT:
        hits = bw[bw["cell_type"].fillna("").str.split("; ").apply(lambda x: LAB[c] in x)]
        won.append("; ".join(f"{g} ({k})" for g, k in zip(hits["gene"], hits["code"])) or "--")
        d = dw[dw["Cell type"] == LAB[c]].sort_values(["E2G score", "ABC"], ascending=False)
        top.append("--" if d.empty else
                   f"{d.iloc[0]['E2G score']:.3f} ({d.iloc[0]['Best gene']}, {CODE_OF[d.iloc[0]['Locus']]})")
    vals = {CTW_COLS[0]: won, CTW_COLS[2]: top}
    for k in CTW_COLS[1:2] + CTW_COLS[3:]:
        vals[k] = [sw.loc[LAB[c], k] for c in CT]
    for k in CTW_COLS:
        ctw[f"±{W} kb: {k}"] = vals[k]
    assert sum(len(x.split("; ")) for x in won if x != "--") >= len(bw)   # every best link credited to its cell type(s)
ORDER = ["B", "T/NK", "Myeloid", "Progenitor", "Erythroid"]
ctw = ctw.sort_values(["Lineage", "Cell type"], key=lambda x: x.map(ORDER.index) if x.name == "Lineage" else x).reset_index(drop=True)
STATS_NOTE = [
    "Mean best score per locus: for each locus, the highest E2G score of the cell type's links overlapping the window "
    f"(0 when none); mean and median over the {NL} loci. Median (loci with a link): over loci with a link only.",
    f"Observed mean best score (binned): the same on {BIN // 1000}-kb bins (the scale of the permutation test). Random windows: "
    f"{NPERM:,} sets of {NL} windows of the same size, each on its locus's chromosome, more than 1 Mb from any of the {len(loci)} loci "
    "and outside the HLA region (chr6 29.24-33.86 Mb); "
    "mean, SD and 2.5% / 97.5% of the set means. Fold vs random = observed / mean of the random sets.",
    f"Permutation P = (1 + random sets >= observed) / (1 + {NPERM:,}): is the cell type's score at our loci higher than "
    "elsewhere on the same chromosomes (enrichment against its own background).",
    "Specificity: fold minus the mean fold of all 31 cell types, compared with the same quantity in each random set; "
    f"P = (1 + random sets >= observed) / (1 + {NPERM:,}). Tests whether the cell type is enriched more than the others.",
    "Loci where it has the best link: loci where this cell type holds the highest E2G link of the 31 (ties count for every "
    "tied cell type); descriptive, not tested.",
    "q: Benjamini-Hochberg over the 31 cell types within this window. Significant = specificity q < 0.05. "
    "Rows sorted by specificity P."]
XL = os.path.join(OUT, "sce2g_window_scan.xlsx")
with pd.ExcelWriter(XL, engine="openpyxl") as w:
    overview.to_excel(w, sheet_name="Overview", index=False)
    summ.to_excel(w, sheet_name="Overview", index=False, startrow=len(overview) + 2)
    wide.to_excel(w, sheet_name="Best gene per round", index=False, startrow=1)
    for W in ROUNDS:
        cw = ct[ct["Round (± kb)"] == W].drop(columns="id").sort_values("Specificity P (vs other cell types)")
        cw.to_excel(w, sheet_name=f"Stats ±{W} kb", index=False, startrow=len(STATS_NOTE) + 1)
        pd.DataFrame({f"Cell-type statistics, lead SNP ± {W} kb ({NL} loci, 31 cell types, {NPERM:,} random window sets)":
                      STATS_NOTE}).to_excel(w, sheet_name=f"Stats ±{W} kb", index=False)
    ctw.to_excel(w, sheet_name="Cell types by window", index=False, startrow=1)
    ct.drop(columns="id").to_excel(w, sheet_name="Cell types per round", index=False)
    qm.to_excel(w, sheet_name="Cell type q matrix", index=False)
    pd.DataFrame(detail).to_excel(w, sheet_name="Detail", index=False)

# ---- formatting ----
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

NAVY = "1F3864"
thin = Side(style="thin", color="BFBFBF")
BOX = Border(left=thin, right=thin, top=thin, bottom=thin)
fill = lambda c: PatternFill("solid", fgColor=c)
wb = load_workbook(XL)


def head(ws, r):
    for c in ws[r]:
        if c.value is not None:
            c.font, c.fill, c.border = Font(bold=True, color="FFFFFF"), fill(NAVY), BOX
            c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    ws.row_dimensions[r].height = 42


ws = wb["Overview"]
ws.column_dimensions["A"].width = 16
ws.cell(1, 1).font = Font(bold=True, size=13, color=NAVY)
ws.cell(1, 1).fill = PatternFill(None)
for r in range(2, len(overview) + 2):
    ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=7)
    ws.cell(r, 1).alignment = Alignment(wrap_text=True, vertical="top")
    ws.row_dimensions[r].height = 32
head(ws, len(overview) + 3)
for col, wd in zip("BCDEFG", [16, 16, 18, 20, 20, 60]):
    ws.column_dimensions[col].width = wd

ws = wb["Best gene per round"]
n_id, per = 7, 9
band = ["DDEBF7", "E2EFDA", "FCE4D6", "EDE2F6", "FFF2CC"]
for i, W in enumerate(ROUNDS):
    c0 = n_id + 1 + i * per
    ws.merge_cells(start_row=1, start_column=c0, end_row=1, end_column=c0 + per - 1)
    c = ws.cell(1, c0, f"Lead SNP ± {W} kb")
    c.font, c.fill, c.alignment = Font(bold=True, color=NAVY), fill(band[i]), Alignment(horizontal="center")
    for j in range(c0, c0 + per):
        h = ws.cell(2, j).value
        ws.cell(2, j, h.split(": ", 1)[1])
        ws.column_dimensions[get_column_letter(j)].width = 13 if (j - c0) else 14
head(ws, 2)
hdr = [c.value for c in ws[2]]
for r in range(3, ws.max_row + 1):
    first = ws.cell(r, hdr.index("Consensus best gene (most windows)") + 1).value   # red: differs from the consensus gene
    for j in range(1, ws.max_column + 1):
        c = ws.cell(r, j)
        c.border = BOX
        if j > n_id and j <= n_id + per * len(ROUNDS):
            k = (j - n_id - 1) // per
            c.fill = fill(band[k])
            if (j - n_id - 1) % per == 0:
                c.font = Font(bold=True, color="C00000" if c.value != first else "000000")
            if isinstance(c.value, float) and (j - n_id - 1) % per in (1, 7, 8):
                c.number_format = "0.000"
    if ws.cell(r, 3).value == "novel":
        ws.cell(r, 2).font = Font(bold=True, color="C00000")
for j, wd in enumerate([8, 24, 9, 5, 13, 13, 14], 1):
    ws.column_dimensions[get_column_letter(j)].width = wd
for j in range(n_id + per * len(ROUNDS) + 1, ws.max_column + 1):
    ws.column_dimensions[get_column_letter(j)].width = 16
ws.freeze_panes = ws.cell(3, 3)
ws.auto_filter.ref = f"A2:{get_column_letter(ws.max_column)}{ws.max_row}"

ws = wb["Cell types by window"]
per2 = len(CTW_COLS)
for i, W in enumerate(ROUNDS):
    c0 = 3 + i * per2
    ws.merge_cells(start_row=1, start_column=c0, end_row=1, end_column=c0 + per2 - 1)
    c = ws.cell(1, c0, f"Lead SNP ± {W} kb")
    c.font, c.fill, c.alignment = Font(bold=True, color=NAVY), fill(band[i]), Alignment(horizontal="center")
    for j in range(c0, c0 + per2):
        ws.cell(2, j, ws.cell(2, j).value.split(": ", 1)[1])
        ws.column_dimensions[get_column_letter(j)].width = [46, 11, 26, 9, 10, 9, 11, 12][j - c0]
head(ws, 2)
ws.row_dimensions[2].height = 58
for r in range(3, ws.max_row + 1):
    for j in range(1, ws.max_column + 1):
        c = ws.cell(r, j)
        c.border = BOX
        if j > 2:
            k = (j - 3) % per2
            c.fill = fill(band[(j - 3) // per2])
            c.alignment = Alignment(wrap_text=k == 0, vertical="top")
            if k in (1, 5):
                c.number_format = "0.000"
            elif k == 6:
                c.number_format = "0.00E+00"
                if c.value is not None and c.value < 0.05:
                    c.fill, c.font = fill("C6EFCE"), Font(bold=True, color="006100")
            elif k == 7 and c.value:
                c.fill, c.font = fill("C6EFCE"), Font(bold=True, color="006100")
ws.column_dimensions["A"].width, ws.column_dimensions["B"].width = 22, 11
ws.freeze_panes = "C3"
ws.cell(ws.max_row + 2, 1, "Genes where it holds the best link: target gene of the locus's best link (over all 31 cell types) "
        "when this cell type holds it, with the locus ID (Loc-N); ties credit every tied cell type. Highest E2G score: the cell "
        f"type's strongest link over the {NL} windows, with its target gene and locus ID. Statistics as in the 'Stats' sheets.")

for name in [f"Stats ±{W} kb" for W in ROUNDS] + ["Cell types per round", "Cell type q matrix", "Detail"]:
    ws = wb[name]
    h0 = len(STATS_NOTE) + 2 if name.startswith("Stats") else 1
    if h0 > 1:
        ws.cell(1, 1).font, ws.cell(1, 1).fill, ws.cell(1, 1).border = Font(bold=True, size=13, color=NAVY), PatternFill(None), Border()
        for r in range(2, h0 - 1):
            ws.cell(r, 1).font, ws.cell(r, 1).border = Font(italic=True, color="404040"), Border()
            ws.cell(r, 1).alignment = Alignment(wrap_text=True, vertical="top")
            ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=12)
            ws.row_dimensions[r].height = 30
    head(ws, h0)
    hdr = [c.value for c in ws[h0]]
    for row in ws.iter_rows(min_row=h0 + 1):
        for c, h in zip(row, hdr):
            c.border = BOX
            if isinstance(c.value, float):
                if " P" in h or " q" in h or h.startswith("Specificity q"):
                    c.number_format = "0.00E+00"
                    if (" q" in h) and c.value < 0.05:
                        c.fill, c.font = fill("C6EFCE"), Font(bold=True, color="006100")
                else:
                    c.number_format = "0.000"
            if h == "Significant (q < 0.05)" and c.value:
                c.fill = fill("C6EFCE")
    for j, h in enumerate(hdr, 1):
        ws.column_dimensions[get_column_letter(j)].width = max(12, min(30, len(str(h)) * 0.9))
    ws.freeze_panes = ws.cell(h0 + 1, 3) if name != "Cell type q matrix" else "B2"
    ws.auto_filter.ref = f"A{h0}:{get_column_letter(len(hdr))}{ws.max_row}"
wb.save(XL)

# ---- data for the plots ----
pd_ = {"rounds": ROUNDS, "n_loci": NL, "excluded": EXCL,
       "cell_types": [{"id": c, "label": LAB[c], "lineage": LIN[c]} for c in CT],
       "ct": ct.drop(columns=["Median (loci with a link)"]).rename(columns={
           "Round (± kb)": "round", "Cell type": "label", "Loci where it has the best link": "won",
           "Mean best score per locus": "mean", "Median best score per locus": "median", "Specificity q (BH)": "qw", "Fold vs random": "fold",
           "Loci with a link": "n"})[["round", "id", "label", "won", "mean", "median", "qw", "n", "fold"]].to_dict("records"),
       "loci": [{"code": r["Code"], "label": r["Locus"], "kn": r["Known/novel"], "nearest": r["Nearest protein-coding gene"],
                 "consensus": r["Consensus best gene (most windows)"], "n_cons": int(r["Windows where the consensus gene is best (of 5)"]),
                 "genes": [r[f"±{W} kb: best gene"] if isinstance(r[f"±{W} kb: best gene"], str) else "" for W in ROUNDS],
                 "scores": [None if pd.isna(r[f"±{W} kb: E2G score"]) else float(r[f"±{W} kb: E2G score"]) for W in ROUNDS],
                 "mean": [None if pd.isna(r[f"±{W} kb: mean E2G (cell types with a link)"]) else
                          float(r[f"±{W} kb: mean E2G (cell types with a link)"]) for W in ROUNDS],
                 "median": [None if pd.isna(r[f"±{W} kb: median E2G (cell types with a link)"]) else
                            float(r[f"±{W} kb: median E2G (cell types with a link)"]) for W in ROUNDS]}
                for _, r in wide.iterrows()]}
open(os.path.join(OUT, "plot_data.js"), "w", encoding="utf-8", newline="\n").write(
    "window.DATA = " + json.dumps(pd_, default=float) + ";\n")
print(summ.to_string(index=False))
sig = ct[ct["Significant (q < 0.05)"] != ""][["Round (± kb)", "Cell type", "Loci where it has the best link",
                                              "Fold vs random", "Specificity q (BH)"]]
print(sig.to_string(index=False))
