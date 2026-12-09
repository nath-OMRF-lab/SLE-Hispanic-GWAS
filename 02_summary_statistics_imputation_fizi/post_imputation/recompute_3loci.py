#!/usr/bin/env python
"""METAL (9 cohorts) and MR-MEGA (9 cohorts) for N4BP1, ZNF423 and MEN1 with FIZI-imputed external cohorts.

The lead SNPs are missing from some external cohorts' GWAS files:
  N4BP1  rs1362581  16:48,862,650  missing Bentham, Julia
  ZNF423 rs9938606  16:49,629,206  missing Julia
  MEN1   rs11231874 11:64,578,305  missing Bentham, Julia, Wang
They were imputed with FIZI (this folder's pipeline, 20 Mb regions, inputs/regions_3loci.txt) and filtered by
its step 05 (R2.BLUP >= 0.6, MAF >= 0.001, EAF from the 1000G reference panel aligned to A_EFFECT).
Imputed Z -> BETA/SE: SE = 1 / sqrt(2 * EAF * (1 - EAF) * Neff), BETA = Z * SE, Neff = effective N.

Per-cohort observed rows are the harmonized MR-MEGA inputs of the 9-cohort meta-analysis (03_meta_analysis,
target all9_3pc_min2_v2, analysis_mrmega_input/). METAL: SCHEME STDERR, GENOMICCONTROL OFF, P = 2*norm.sf(|Z|)
(as run_metal.py / recalculate_pvalues_metal.py). MR-MEGA: --pc 3 --precalculated on the 9-cohort run's
genome-wide ancestry axes (mds_axes/axes.tsv).

Usage:
  python recompute_3loci.py --meta-dir ../03_meta_analysis/results/all9_3pc_min2_v2 \
      --fizi-dir results_3loci/05_filter_fizi --metal path/to/metal --mrmega path/to/MR-MEGA --out out

Step 1 (validation): observed-only rows must reproduce the main 9-cohort METAL and MR-MEGA P-values.
Step 2: add the imputed rows that passed step 05; write out/3loci_results.tsv.
"""
import csv
import gzip
import math
import os
import subprocess
import sys

from scipy.stats import norm

import argparse

_ap = argparse.ArgumentParser(description="9-cohort METAL / MR-MEGA with FIZI-imputed external cohorts")
_ap.add_argument("--meta-dir", required=True, help="results/all9_3pc_min2_v2 of 03_meta_analysis")
_ap.add_argument("--fizi-dir", required=True, help="<results_dir>/05_filter_fizi of this folder's pipeline")
_ap.add_argument("--metal", required=True, help="METAL executable")
_ap.add_argument("--mrmega", required=True, help="MR-MEGA executable")
_ap.add_argument("--out", default="out", help="output folder")
_args = _ap.parse_args()
OUT = _args.out; os.makedirs(OUT, exist_ok=True)
R9 = _args.meta_dir
SSIMP = _args.fizi_dir
MRMEGA, METAL = _args.mrmega, _args.metal

SNPS = {  # rsid: (gene, chr, pos, fizi region id, cohorts to impute)
    "rs1362581": ("N4BP1", "16", "48862650", "r0001", ["bentham", "julia"]),
    "rs9938606": ("ZNF423", "16", "49629206", "r0001", ["julia"]),
    "rs11231874": ("MEN1", "11", "64578305", "r0002", ["bentham", "julia", "wang"]),
}
# main-run cohort order (= direction-string order LAMR, MEX1, MEX2, CLM, YUC, Bentham, Julia, FIN, Wang)
COHORTS = ["lamr_3pc", "mex_dedup_v2_3pc", "mex123_dedup_v2_3pc", "clm_3pc", "yuc_3pc", "bentham", "julia", "fin", "wang"]
# Dataset names of Bentham / Julia in the 9-cohort run (03_meta_analysis target all9_3pc_min2_v2, with the
# allele-frequency fix): bentham_eaffix / julia_eaffix. Observed rows and axes come from that run.
RUN_NAME = {"bentham": "bentham_eaffix", "julia": "julia_eaffix"}
OBS_SRC = {c: os.path.join(R9, "analysis_mrmega_input", RUN_NAME.get(c, c) + ".txt") for c in COHORTS}
# effective N = 4 / (1/cases + 1/controls); article: Bentham 4,036 / 6,959, Julia 907 / 1,524, Wang 4,222 / 8,431
NEFF = {"bentham": 4 / (1 / 4036 + 1 / 6959), "julia": 4 / (1 / 907 + 1 / 1524), "wang": 4 / (1 / 4222 + 1 / 8431)}
FIZI_DS = {"bentham": "Bentham", "julia": "Julia", "wang": "Wang"}
# Sign of the imputed Z. With correctly labelled input files (as required, see README.md) no correction is applied.
# The published values were produced from copies of the Bentham and Julia files whose effect / other allele labels
# were swapped, corrected afterwards by negating the imputed Z (SIGN_FIX = -1); with correctly labelled input the
# results are identical.
SIGN_FIX = {"bentham": 1, "julia": 1, "wang": 1}
HDR = "MARKERNAME\tEA\tNEA\tEAF\tBETA\tSE\tCHROMOSOME\tPOSITION\tN\n"

axes = {}
for line in open(os.path.join(R9, "mds_axes", "axes.tsv")).read().splitlines()[1:]:
    d, *pcs = line.split("\t"); axes[d] = pcs


def observed(rsid):
    rows = {}
    for c in COHORTS:
        for line in open(OBS_SRC[c]):
            if line.startswith(rsid + "\t"):
                rows[c] = line if line.endswith("\n") else line + "\n"
                break
    return rows


def imputed(rsid, cohort, chrom, pos, rid):
    """(row line, info dict) from the step-05 filtered FIZI output, or (None, reason)"""
    f = f"{SSIMP}/{FIZI_DS[cohort]}/{rid}.filtered.tsv.gz"
    if not os.path.exists(f):
        return None, "no step-05 output"
    with gzip.open(f, "rt") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for d in r:
            if d["CHR"] == chrom and d["BP"] == pos:
                if d["TYPE"] != "imputed":
                    return None, f"TYPE={d['TYPE']} (observed?)"
                eaf, z = float(d["EAF"]), float(d["Z"]) * SIGN_FIX.get(cohort, 1)
                se = 1 / math.sqrt(2 * eaf * (1 - eaf) * NEFF[cohort]); b = z * se
                line = f"{rsid}\t{d['A_EFFECT']}\t{d['A_ALT']}\t{eaf}\t{b}\t{se}\t{chrom}\t{pos}\t{NEFF[cohort]}\n"
                return line, {"R2": float(d["R2.BLUP"]), "Z": z, "P": float(d["P"]), "EAF": eaf, "EA": d["A_EFFECT"]}
    return None, "not in filtered output (R2 < 0.6, MAF, palindromic or not imputed)"


def write_inputs(tag, rows):
    paths = {}
    for c in COHORTS:
        if c in rows:
            p = os.path.join(OUT, f"{tag}_{c}.txt"); open(p, "w").write(HDR + rows[c]); paths[c] = p
    return paths


def run_metal(tag, paths):
    script = ["MARKERLABEL MARKERNAME", "ALLELELABELS EA NEA", "EFFECTLABEL BETA", "STDERRLABEL SE", "FREQLABEL EAF",
              "AVERAGEFREQ ON", "MINMAXFREQ ON", "SCHEME STDERR", "GENOMICCONTROL OFF", ""]
    script += [f"PROCESS {paths[c]}" for c in COHORTS if c in paths]
    out = os.path.join(OUT, f"{tag}_metal")
    script += [f"OUTFILE {out} .tbl", "ANALYZE HETEROGENEITY", "QUIT", ""]
    sp = os.path.join(OUT, f"{tag}_metal.txt"); open(sp, "w").write("\n".join(script))
    r = subprocess.run([METAL, sp], capture_output=True, text=True)
    lines = open(out + "1.tbl").read().splitlines()
    d = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    d["P_recalc"] = 2 * norm.sf(abs(float(d["Effect"]) / float(d["StdErr"])))
    return d


def run_mrmega(tag, paths):
    fl = os.path.join(OUT, f"{tag}_filelist.txt")
    with open(fl, "w") as f:
        for c in COHORTS:
            if c in paths:
                f.write(paths[c] + " " + " ".join(axes[RUN_NAME.get(c, c)]) + "\n")
    prefix = os.path.join(OUT, f"{tag}_mrmega")
    r = subprocess.run([MRMEGA, "--qt", "-i", fl, "-o", prefix, "--pc", "3", "--precalculated"], capture_output=True, text=True)
    if not os.path.exists(prefix + ".result"):
        raise SystemExit(r.stdout + r.stderr)
    lines = open(prefix + ".result").read().splitlines()
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


def main_run(rsid):
    res = {}
    for kind, f, col in (("metal", os.path.join("pvalue_recalc_metal", "metal.recalculated.result"), 2),
                         ("mrmega", os.path.join("pvalue_recalc", "mrmega.recalculated.result"), 0)):
        with open(os.path.join(R9, f)) as fh:
            h = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                p = line.split("\t")
                if p[col] == rsid:
                    res[kind] = dict(zip(h, line.rstrip("\n").split("\t"))); break
    return res


rows_out = []
for rsid, (gene, chrom, pos, rid, to_impute) in SNPS.items():
    obs = observed(rsid)
    main = main_run(rsid)
    # --- step 1: validation (observed only)
    p = write_inputs(f"{gene}_obs", obs)
    vm, vg = run_metal(f"{gene}_obs", p), run_mrmega(f"{gene}_obs", p)
    ok_m = abs(vm["P_recalc"] / float(main["metal"]["P-value"]) - 1) < 1e-3
    ok_g = abs(float(vg["P-value_association"]) / float(main["mrmega"]["P-value_association"]) - 1) < 1e-3
    print(f"[{gene}] observed cohorts: {sorted(obs)}")
    print(f"  validation METAL P {vm['P_recalc']:.4g} vs main {float(main['metal']['P-value']):.4g}  {'OK' if ok_m else 'MISMATCH'}")
    print(f"  validation MR-MEGA P {float(vg['P-value_association']):.4g} vs main "
          f"{float(main['mrmega']['P-value_association']):.4g}  {'OK' if ok_g else 'MISMATCH'}")
    if not (ok_m and ok_g):
        sys.exit("validation failed -- not proceeding")
    # --- step 2: add imputed rows
    allrows, imp_info = dict(obs), {}
    for c in to_impute:
        line, info = imputed(rsid, c, chrom, pos, rid)
        imp_info[c] = info
        if line:
            allrows[c] = line
        print(f"  imputed {c}: {info}")
    p = write_inputs(f"{gene}_imp", allrows)
    m, g = run_metal(f"{gene}_imp", p), run_mrmega(f"{gene}_imp", p)
    print(f"  METAL(9) with imputed: P {m['P_recalc']:.4g} (was {float(main['metal']['P-value']):.4g}), "
          f"Effect {m['Effect']} ({m['Allele1']}), I2 {m['HetISq']}, dir {m['Direction']}")
    print(f"  MR-MEGA(9) with imputed: P {float(g['P-value_association']):.4g} (was "
          f"{float(main['mrmega']['P-value_association']):.4g}), beta_0 {g['beta_0']} ({g['EA']}), se_0 {g['se_0']}, "
          f"Ncohort {g['Ncohort']}, dir {g['Effects']}")
    rows_out.append({"gene": gene, "rsid": rsid, "chr": chrom, "pos": pos,
                     "imputed_used": ",".join(c for c in to_impute if c in allrows),
                     "imputed_info": "; ".join(f"{c}: {v}" for c, v in imp_info.items()),
                     "metal_A1": m["Allele1"], "metal_A2": m["Allele2"], "metal_effect": m["Effect"], "metal_se": m["StdErr"],
                     "metal_P": m["P_recalc"], "metal_dir": m["Direction"], "metal_HetISq": m["HetISq"],
                     "metal_HetPVal": m["HetPVal"],
                     "mrmega_EA": g["EA"], "mrmega_beta0": g["beta_0"], "mrmega_se0": g["se_0"],
                     "mrmega_P": g["P-value_association"], "mrmega_dir": g["Effects"], "mrmega_N": g["Ncohort"],
                     "mrmega_anc_het_P": g["P-value_ancestry_het"], "mrmega_anc_het_chisq": g["chisq_ancestry_het"],
                     "mrmega_res_het_P": g["P-value_residual_het"],
                     **{f"imp_{c}_{k}": (v.get(k) if isinstance(v, dict) else None)
                        for c, v in imp_info.items() for k in ("P", "Z", "R2", "EAF", "EA")}})
with open(os.path.join(OUT, "3loci_results.tsv"), "w", newline="") as f:
    keys = sorted({k for r in rows_out for k in r}, key=lambda k: list(rows_out[0]).index(k) if k in rows_out[0] else 999)
    w = csv.DictWriter(f, keys, delimiter="\t"); w.writeheader(); w.writerows(rows_out)
print("wrote", os.path.join(OUT, "3loci_results.tsv"))
