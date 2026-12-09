#!/usr/bin/env python
"""Collapsed-Tractor SNPs that are both GWAS- and local-ancestry-significant, ranked by GWAS P (Supplementary Table ST11).

Candidates per gene (within +/-500 kb of the GWAS lead) and collapsed model (AMR vs Non-AMR, EUR vs Non-EUR; 10-PC run):
  - in the Hispanic GWAS (His-METAL 5-cohort; matched on chr:pos + both alleles) with His-METAL P < 5e-3, AND
  - local-ancestry term of that Tractor model P < 0.05.
The best SNP per gene x model = the candidate with the lowest His-METAL P. It is written once per metric (local ancestry,
ancestry dosage, non-ancestry dosage) in the same columns as select_collapsed_top_snps.py, so gwas_lookup_topsnps.py and
build_collapsed_top_snps_excel.py can take it.
Outputs (<out dir>): gwasla_top_snps.tsv (best SNP), gwasla_all_candidates.tsv (every qualifying SNP, ranked by His-METAL P)
  LA_RESULTS_DIR=... HIS_METAL=path/to/His-METAL.result python select_gwas_la_snps.py <out dir>
The LEAD positions below are the article lead SNPs (lowest P across His-METAL, METAL-9 and MR-MEGA-9); in the article run
they were substituted into this script by a wrapper (14_st11_candidates_newlead.py), here they are written in directly.
Gene names are the labels used when the script ran: MEN1 = Loc-71 (MAP4K2), LINC00502 = Loc-67 (PCGF5); GPT2, N4BP1
and ZNF423 lie in the merged chromosome 16 locus Loc-91 (ZNF423).
"""
import csv
import math
import os

D = os.path.join(os.environ["LA_RESULTS_DIR"], "tractor_gwas_collapsed")   # collapsed scans (tractor_scans.sbatch tasks 14-19)
HISP = os.environ["HIS_METAL"]   # His-METAL result (tab-separated; chr, pos, ..., Allele1, Allele2 in columns 1, 2, 4, 5; "P-value")
LEAD = {"MEN1": ("11", 64567692, "rs2301564"), "LINC00502": ("10", 92862341, "rs734627"),
        "GPT2": ("16", 46964357, "rs3217619"), "N4BP1": ("16", 48862650, "rs1362581"),
        "ZNF423": ("16", 49629206, "rs9938606")}
WIN = 500000
GWAS_P, LA_P = 5e-3, 0.05
MODELS = {"AMR_Non_AMR": ("AMR", "Non_AMR"), "EUR_Non_EUR": ("EUR", "Non_EUR")}
import sys  # noqa: E402
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

his = {}
with open(HISP) as f:
    h = f.readline().rstrip("\n").split("\t")
    ip = h.index("P-value")
    for line in f:
        p = line.rstrip("\n").split("\t")
        c, pos = p[0], int(p[1])
        if any(c == lc and abs(pos - lp) <= WIN for lc, lp, _ in LEAD.values()):
            his[(c, pos, frozenset((p[3].upper(), p[4].upper())))] = float(p[ip])

top, allc = [], []
for model, (ai, aj) in MODELS.items():
    for chrom in sorted({v[0] for v in LEAD.values()}):
        rows = []
        with open(f"{D}/chr{chrom}.model_{model}.gwas.tsv") as f:
            h = f.readline().rstrip("\n").split("\t")
            for line in f:
                r = dict(zip(h, line.rstrip("\n").split("\t")))
                hp = his.get((chrom, int(r["POS"]), frozenset((r["REF"].upper(), r["ALT"].upper()))))
                if hp is not None and hp < GWAS_P and r["p_local_ancestry"] != "NA" and float(r["p_local_ancestry"]) < LA_P:
                    r["hisP"] = hp
                    rows.append(r)
        for gene, (c, lp, lrs) in LEAD.items():
            if c != chrom:
                continue
            cand = sorted([r for r in rows if abs(int(r["POS"]) - lp) <= WIN], key=lambda r: (r["hisP"], float(r["p_local_ancestry"])))
            for rank, r in enumerate(cand, 1):
                allc.append({"model": model, "gene": gene, "rank_by_gwas_P": rank, "snp": r["ID"], "pos": int(r["POS"]),
                             "ref": r["REF"], "alt": r["ALT"], "lead": lrs, "dist_to_lead_kb": round((int(r["POS"]) - lp) / 1000, 1),
                             "hisMETAL_P": r["hisP"],
                             **{f"{k}_{col}": r[f"{k}_{col}"] for col in ("local_ancestry", "dosage_i", "dosage_j") for k in ("beta", "p")}})
            if not cand:
                print(f"{model} {gene}: no SNP passes"); continue
            b = cand[0]
            for col, metric in (("local_ancestry", f"Local ancestry ({ai})"), ("dosage_i", f"{ai} dosage"), ("dosage_j", f"{aj} dosage")):
                beta = float(b[f"beta_{col}"])
                top.append({"model": model, "gene": gene, "metric": metric, "snp": b["ID"], "pos": int(b["POS"]), "ref": b["REF"],
                            "alt": b["ALT"], "lead": lrs, "dist_to_lead_kb": round((int(b["POS"]) - lp) / 1000, 1), "st10_dist": "",
                            "beta_linear": beta, "se": float(b[f"se_{col}"]), "p": float(b[f"p_{col}"]), "st10_or": math.exp(beta),
                            "hisMETAL_P": b["hisP"], "n_candidates": len(cand)})
            print(f"{model:12} {gene:9} best {b['ID']:>14} {round((int(b['POS']) - lp) / 1000, 1):>7} kb  His-METAL P={b['hisP']:.2e}  "
                  f"LA P={float(b['p_local_ancestry']):.2e}  dosage_i P={b['p_dosage_i']}  dosage_j P={b['p_dosage_j']}  (n qualifying: {len(cand)})")

for name, rows in (("gwasla_top_snps.tsv", top), ("gwasla_all_candidates.tsv", allc)):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
