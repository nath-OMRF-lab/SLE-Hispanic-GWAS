#!/usr/bin/env python
"""Lead-partner LD table (r2 >= 0.6) for prior_reports.py.

This is section 1 ("leads and LD pairs") and the table writer of the original coding_ld_search.py, copied without
change of logic. The original script also annotated every partner with Ensembl VEP (coding consequence, SIFT,
PolyPhen-2, CADD); that annotation is not used by the novelty check and is left out here, so the output has the
LD columns only.

Inputs (written by ld_partners.py in this folder):
  leads_panel.tsv   lead per locus and its panel ID (alternative SNV where the lead is not in the panel)
  ld_r2_0.6.ld      plink 1.9 --r2 dprime with-freqs: every panel SNV within +/-1 Mb of a lead with r2 >= 0.6
Output: <out .tsv.gz> with columns code, label, known_novel, lead_snp, lead_used, partner, chr, pos, r2, dprime, maf
  python -I ld_partners_table.py <out .tsv.gz>
"""
import csv
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]

# ------------------------------------------------------------------ 1. leads and LD pairs
leads = {r["code"]: r for r in csv.DictReader(open(os.path.join(HERE, "leads_panel.tsv"), encoding="utf-8"), delimiter="\t")}
by_id = {}
for r in leads.values():
    if r["panel_id"]:
        by_id.setdefault(r["panel_id"], []).append(r["code"])
pairs = []
with open(os.path.join(HERE, "ld_r2_0.6.ld"), encoding="utf-8") as f:
    head = f.readline().split()
    for line in f:
        x = dict(zip(head, line.split()))
        for code in by_id.get(x["SNP_A"], []):
            pairs.append({"code": code, "partner": x["SNP_B"], "chr": x["CHR_B"], "pos": int(x["BP_B"]), "r2": float(x["R2"]),
                          "dprime": float(x["DP"]), "maf": float(x["MAF_B"]), "lead_maf": float(x["MAF_A"])})
for r in leads.values():  # the lead itself
    if r["panel_id"]:
        c, p = r["panel_id"].split(":")[:2]
        pairs.append({"code": r["code"], "partner": r["panel_id"], "chr": c, "pos": int(p), "r2": 1.0, "dprime": 1.0,
                      "maf": float("nan"), "lead_maf": float("nan"), "is_lead": True})
_u = {}
for p in pairs:  # plink can also report the lead with itself: one row per (locus, partner), the lead flag kept
    k = (p["code"], p["partner"])
    if k not in _u or p.get("is_lead"):
        _u[k] = p
pairs = list(_u.values())
print(f"{len(pairs):,} lead-partner pairs (r2 >= 0.6, leads included) at {len({p['code'] for p in pairs})} loci")

# ------------------------------------------------------------------ output (LD columns of ld_partners_annotated.tsv.gz)
cols = ["code", "label", "known_novel", "lead_snp", "lead_used", "partner", "chr", "pos", "r2", "dprime", "maf"]


def row(p):
    L = leads[p["code"]]
    return {"code": p["code"], "label": L["label"], "known_novel": L["known_novel"], "lead_snp": L["lead_snp"],
            "lead_used": L["panel_id"] + ("" if L["panel_source"] == "lead" else f" ({L['panel_source']})"),
            **{k: p.get(k, "") for k in cols[5:]}}


pairs.sort(key=lambda p: (int(p["code"][4:]), -p["r2"], p["pos"]))
with gzip.open(OUT, "wt", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(row(p) for p in pairs)
print("written", OUT)
