#!/usr/bin/env python
"""Per-dataset table for the imputed lead variants (Supplemental Table 'imputation sensitivity').

Loci: MAP4K2 proxy rs11231874 (MEN1 region; proxy of the C/G lead rs2301564, r2 0.98 in 1000 Genomes AMR), Loc-91
rs1362581 (near N4BP1) and Loc-91 lead rs9938606 (ZNF423), imputed with FIZI over 20 Mb regions (inputs/regions_3loci.txt).
One row per dataset (9 cohorts): data status (observed / imputed / missing), FIZI R2.BLUP, effective N, effect-allele
frequency, OR and P for METAL's effect allele, plus meta-analysis rows: His-METAL (5 cohorts), METAL-9 and MR-MEGA-9
as reported (MR-MEGA for MEN1 and N4BP1 fitted on the cohorts that carry the variant: 03_meta_analysis targets
men1_stable_mrmega and n4bp1_stable_mrmega) and METAL-9 / MR-MEGA-9 with the imputed cohorts added
(recompute_3loci.py). gnomAD v2.1.1 genomes (GRCh37) allele counts, fetched 2026-09-28 from the gnomAD API:
EUR = non-Finnish European (NFE), EAS, AMR (Latino/admixed American), FIN.

Usage:
  python build_imputation_table.py --meta-root ../03_meta_analysis/results --fizi-dir results_3loci/05_filter_fizi \
      --recompute out/3loci_results.tsv --out out/Imputation_Sensitivity_3loci.xlsx
"""
import argparse
import csv
import gzip
import math
import os

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy.stats import norm

ap = argparse.ArgumentParser(description="per-dataset imputation table")
ap.add_argument("--meta-root", required=True, help="results/ folder of 03_meta_analysis (one subfolder per target)")
ap.add_argument("--fizi-dir", required=True, help="<results_dir>/05_filter_fizi of this folder's pipeline")
ap.add_argument("--recompute", default=os.path.join("out", "3loci_results.tsv"), help="output of recompute_3loci.py")
ap.add_argument("--out", default=os.path.join("out", "Imputation_Sensitivity_3loci.xlsx"))
args = ap.parse_args()
MR = args.meta_root
OUTX = args.out
os.makedirs(os.path.dirname(os.path.abspath(OUTX)), exist_ok=True)

# gnomAD v2.1.1 genomes: (alt allele, {pop: (ac, an)}) -- alt-allele counts as returned by the API
GNOMAD = {
    "rs1362581": ("16-48862650-G-T", "T", {"nfe": (73, 15408), "eas": (194, 1552), "amr": (263, 846), "fin": (34, 3468)}),
    "rs9938606": ("16-49629206-G-C", "C", {"nfe": (4399, 15390), "eas": (433, 1550), "amr": (420, 844), "fin": (1315, 3472)}),
    "rs11231874": ("11-64578305-G-A", "A", {"nfe": (60, 15422), "eas": (477, 1556), "amr": (84, 846), "fin": (68, 3476)}),
}
LOCI = [  # (locus code, gene, rsid, chr, pos, METAL effect allele, other allele)
    ("Loc-91", "N4BP1", "rs1362581", "16", "48862650", "T", "G"),
    ("Loc-91", "ZNF423", "rs9938606", "16", "49629206", "C", "G"),
    ("Loc-71", "MEN1", "rs11231874", "11", "64578305", "A", "G"),
]
COHORTS = [("lamr_3pc", "LAMR (Alarcon-Riquelme et al. 2016)", "Hispanic"), ("mex_dedup_v2_3pc", "MEX1", "Hispanic"),
           ("mex123_dedup_v2_3pc", "MEX2", "Hispanic"), ("clm_3pc", "CLM", "Hispanic"), ("yuc_3pc", "YUC", "Hispanic"),
           ("bentham", "Bentham et al. 2015", "European"), ("julia", "Julia et al. 2018", "European"),
           ("fin", "Sakaue et al. 2021", "European"), ("wang", "Wang et al. 2021", "East Asian")]
# observed rows: harmonized MR-MEGA inputs (Hispanic 5 from n4bp1_stable_mrmega, genome-wide; external 4 from the
# 9-cohort run all9_3pc_min2_v2, where Bentham / Julia are bentham_eaffix / julia_eaffix)
OBS = {c: os.path.join(MR, "n4bp1_stable_mrmega", "analysis_mrmega_input", c + ".txt") for c, _, _ in COHORTS[:5]}
OBS.update({c: os.path.join(MR, "all9_3pc_min2_v2", "analysis_mrmega_input",
                            {"bentham": "bentham_eaffix", "julia": "julia_eaffix"}.get(c, c) + ".txt") for c, _, _ in COHORTS[5:]})
# effective N = 4 / (1/cases + 1/controls); article: Bentham 4,036 / 6,959, Julia 907 / 1,524, Wang 4,222 / 8,431
NEFF = {"bentham": 4 / (1 / 4036 + 1 / 6959), "julia": 4 / (1 / 907 + 1 / 1524), "wang": 4 / (1 / 4222 + 1 / 8431),
        "fin": 2584.5326198823386}
FIZI = {"bentham": "Bentham", "julia": "Julia", "wang": "Wang", "fin": "Fin"}
# No sign correction with correctly labelled input files (see recompute_3loci.py and README.md, 'Allele labels').
SIGN_FIX = {"bentham": 1, "julia": 1, "wang": 1}
IMPUTE_3 = {"rs1362581": ("r0001", ["bentham", "julia"]), "rs9938606": ("r0001", ["julia"]),
            "rs11231874": ("r0002", ["bentham", "julia", "wang"])}


def aligned(ea, eaf, b, ea_metal):
    """(EAF, beta) for METAL's effect allele"""
    return (eaf, b) if ea.upper() == ea_metal.upper() else (1 - eaf, -b)


def observed_row(c, rsid):
    for line in open(OBS[c]):
        if line.startswith(rsid + "\t"):
            p = line.rstrip("\n").split("\t")
            return {"EA": p[1], "EAF": float(p[3]), "BETA": float(p[4]), "SE": float(p[5]), "N": float(p[8])}
    return None


def fizi_row(ds, rid, chrom, pos):
    """filtered (step 05) FIZI row if present, else None"""
    f = f"{args.fizi_dir}/{ds}/{rid}.filtered.tsv.gz"
    if os.path.exists(f):
        with gzip.open(f, "rt") as fh:
            for d in csv.DictReader(fh, delimiter="\t"):
                if d["CHR"] == chrom and d["BP"] == pos:
                    return d
    return None


def scan(path, ids, key="MarkerName"):
    out = {}
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        k = h.index(key)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[k] in ids:
                out[p[k]] = dict(zip(h, p))
    return out


# Reference (reported) values at each SNP, read from the meta-analysis result files of 03_meta_analysis:
# His-METAL = hisp_yuc_3pc_min3, METAL-9 = all9_3pc_min2_v2, MR-MEGA-9 = all9_3pc_min2_v2, or for MEN1 / N4BP1 the
# reruns on the cohorts that carry the variant (men1_stable_mrmega, n4bp1_stable_mrmega).
IDS = {rs for _, _, rs, _, _, _, _ in LOCI}
H5 = scan(os.path.join(MR, "hisp_yuc_3pc_min3", "pvalue_recalc_metal", "metal.recalculated.result"), IDS)
M9 = scan(os.path.join(MR, "all9_3pc_min2_v2", "pvalue_recalc_metal", "metal.recalculated.result"), IDS)
G9 = scan(os.path.join(MR, "all9_3pc_min2_v2", "pvalue_recalc", "mrmega.recalculated.result"), IDS)
GST = {"rs11231874": scan(os.path.join(MR, "men1_stable_mrmega", "pvalue_recalc", "mrmega.recalculated.result"), IDS),
       "rs1362581": scan(os.path.join(MR, "n4bp1_stable_mrmega", "pvalue_recalc", "mrmega.recalculated.result"), IDS)}


def ref_values(rs, ea_m):
    """{column: value} of the reported meta-analysis results at rs, ORs for METAL's effect allele ea_m"""
    def s(a):
        return 1 if a.upper() == ea_m.upper() else -1
    v = {}
    h = H5.get(rs)
    if h:
        v["His-METAL (5 cohorts) P"], v["His-METAL (5 cohorts) OR"] = h["P-value"], math.exp(float(h["Effect"]) * s(h["Allele1"]))
    m = M9.get(rs)
    if m:
        v["METAL (9 cohorts) P"], v["METAL (9 cohorts) OR"] = m["P-value"], math.exp(float(m["Effect"]) * s(m["Allele1"]))
    g = GST.get(rs, G9).get(rs)
    if g:
        v["MR-MEGA (9 cohorts) P"], v["MR-MEGA (9 cohorts) OR"] = g["P-value_association"], math.exp(float(g["beta_0"]) * s(g["EA"]))
    return v


rec = {r["rsid"]: r for r in csv.DictReader(open(args.recompute), delimiter="\t")}

out = []
for code, gene, rs, chrom, pos, ea_m, oa_m in LOCI:
    vid, alt, pops = GNOMAD[rs]
    gaf = {k: (ac / an if alt == ea_m else 1 - ac / an) for k, (ac, an) in pops.items()}
    base = [code, gene, rs, f"{chrom}:{int(pos):,}", f"{ea_m}/{oa_m}"]
    gcols = [round(gaf["nfe"], 4), round(gaf["eas"], 4), round(gaf["amr"], 4), round(gaf["fin"], 4)]
    for c, label, anc in COHORTS:
        status, r2, n, eaf, orv, p = None, None, None, None, None, None
        o = observed_row(c, rs)
        rid, to_imp = IMPUTE_3[rs]
        if o:
            eaf, b = aligned(o["EA"], o["EAF"], o["BETA"], ea_m)
            status, n, orv, p = "Observed", o["N"], math.exp(b), 2 * norm.sf(abs(o["BETA"] / o["SE"]))
        elif c in to_imp:
            d = fizi_row(FIZI[c], rid, chrom, pos)
            if d is not None:
                e_f = float(d["EAF"]); z = float(d["Z"]) * SIGN_FIX.get(c, 1); se = 1 / math.sqrt(2 * e_f * (1 - e_f) * NEFF[c])
                eaf, b = aligned(d["A_EFFECT"], e_f, z * se, ea_m)
                status, r2, n, orv, p = "Imputed (FIZI)", float(d["R2.BLUP"]), NEFF[c], math.exp(b), float(d["P"])
            else:
                status = "Missing: not imputable (C/G strand-ambiguous SNP, excluded by FIZI)"
        else:
            status = "Missing"
        out.append(base + [label, anc, status, r2, (round(n) if n else None), (round(eaf, 4) if eaf is not None else None),
                           (round(orv, 3) if orv else None), p] + gcols)
    a = ref_values(rs, ea_m)
    def artf(k):
        v = a.get(k)
        return float(v) if v not in (None, "") else None
    metas = [("His-METAL (5 cohorts)", "Meta-analysis", "Article (observed)" if rs != "rs11231874" else "Observed (meta-analysis at this SNP)", artf("His-METAL (5 cohorts) OR"), artf("His-METAL (5 cohorts) P")),
             ("METAL (9 cohorts)", "Meta-analysis", "Article (observed cohorts only)" if rs != "rs11231874" else "Observed cohorts only (meta-analysis at this SNP)",
              artf("METAL (9 cohorts) OR"), artf("METAL (9 cohorts) P")),
             ("MR-MEGA (9 cohorts)", "Meta-analysis", {"rs1362581": "Article (fitted on the 7 cohorts with data)", "rs11231874": "Fitted on the 6 cohorts with data",
                                                       "rs9938606": "Article (observed cohorts only)"}[rs],
              artf("MR-MEGA (9 cohorts) OR"), artf("MR-MEGA (9 cohorts) P"))]
    if rs in rec:
        r = rec[rs]
        s_m = 1 if r["metal_A1"].upper() == ea_m else -1
        s_g = 1 if r["mrmega_EA"].upper() == ea_m else -1
        metas += [("METAL (9 cohorts)", "Meta-analysis", f"With imputed cohorts ({r['imputed_used'] or 'none imputable'})",
                   math.exp(s_m * float(r["metal_effect"])), float(r["metal_P"])),
                  ("MR-MEGA (9 cohorts)", "Meta-analysis", f"With imputed cohorts ({r['imputed_used'] or 'none imputable'})",
                   math.exp(s_g * float(r["mrmega_beta0"])), float(r["mrmega_P"]))]
    for lab, anc, st, orv, p in metas:
        out.append(base + [lab, anc, st, None, None, None, (round(orv, 3) if orv else None), p] + gcols)

COLS = ["Locus Code", "Gene", "SNP", "Position (GRCh37)", "Effect/Other allele (METAL)", "Dataset", "Ancestry / Type",
        "Data status", "Imputation R2 (FIZI R2.BLUP)", "N (effective)", "Effect-allele frequency in dataset", "OR (effect allele)",
        "P", "gnomAD EUR (NFE) AF", "gnomAD EAS AF", "gnomAD AMR AF", "gnomAD FIN AF"]
LEGEND = ("Per-dataset association results for the lead SNPs that are missing from some external cohorts' GWAS files, with each "
          "dataset's data status. Imputed (FIZI) = summary-statistics imputation with FIZI 0.7.1 from the 1000 Genomes reference "
          "panel of the cohort's ancestry (EUR for Bentham/Julia/Sakaue, EAS for Wang) in a 20 Mb region around the SNP, kept only if R2.BLUP >= 0.6; BETA/SE derived from the imputed Z with the cohort's effective N and "
          "the reference-panel allele frequency. ZNF423 could not be imputed "
          "into Julia because rs9938606 is a C/G (strand-ambiguous) SNP, which FIZI excludes. Meta-analysis rows give the values "
          "currently reported in the article (MEN1: the 9-cohort meta-analysis at rs11231874; the lead rs2301564 is a C/G SNP that FIZI cannot "
          "impute, and rs11231874 is its proxy, r2 0.98 in 1000 Genomes AMR) and, for N4BP1/ZNF423/MEN1, the values recomputed "
          "with the imputed cohorts added "
          "(METAL fixed-effect, SCHEME STDERR; MR-MEGA on the genome-wide ancestry axes of the 9-cohort MR-MEGA). ORs and all allele frequencies "
          "are for METAL's effect allele. gnomAD: v2.1.1 genomes (GRCh37); EUR = non-Finnish European (NFE), AMR = Latino/admixed "
          "American.")
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Per-dataset P-values"
ws["A1"] = LEGEND; ws.merge_cells(start_row=1, start_column=1, end_row=3, end_column=len(COLS))
ws["A1"].alignment = Alignment(wrap_text=True, vertical="top"); ws.row_dimensions[1].height = 60
for j, c in enumerate(COLS, 1):
    x = ws.cell(4, j, c); x.font = Font(bold=True); x.alignment = Alignment(wrap_text=True, horizontal="center", vertical="center")
    x.fill = PatternFill("solid", fgColor="DDEBF7")
ws.row_dimensions[4].height = 45
FILL = {"Imputed": PatternFill("solid", fgColor="FFF2CC"), "Missing": PatternFill("solid", fgColor="F2F2F2"),
        "Meta": PatternFill("solid", fgColor="E2EFDA")}
for i, r in enumerate(out, 5):
    for j, v in enumerate(r, 1):
        x = ws.cell(i, j, (f"{v:.3e}" if j == 13 and isinstance(v, float) else v))
        x.alignment = Alignment(horizontal="center", vertical="center", wrap_text=(j == 8))
    st, typ = r[7], r[6]
    fill = FILL["Meta"] if typ == "Meta-analysis" else FILL["Imputed"] if st.startswith("Imputed") else FILL["Missing"] if st.startswith("Missing") else None
    if fill:
        for j in range(1, len(COLS) + 1):
            ws.cell(i, j).fill = fill
for j, w in enumerate([9, 8, 11, 13, 10, 28, 16, 34, 11, 10, 11, 9, 11, 10, 9, 9, 9], 1):
    ws.column_dimensions[get_column_letter(j)].width = w
ws.freeze_panes = "F5"
wb.save(OUTX)
print("wrote", OUTX, len(out), "rows")
for r in out:
    print(f"{r[1]:7} {r[5][:28]:28} {r[7][:40]:40} R2={r[8]} EAF={r[10]} OR={r[11]} P={r[12] if r[12] is None else f'{r[12]:.3g}'}")
