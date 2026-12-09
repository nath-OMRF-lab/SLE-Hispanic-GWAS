#!/usr/bin/env python
"""MAP4K2 proxy rs11231874 (MEN1 region): METAL / MR-MEGA (9 cohorts) with each combination of imputed external
cohorts (Supplemental Methods / Supplemental Results, imputation sensitivity).

Writes <out>/men1_sens_{benthamjulia,wang,benthamjuliawang}.tsv with recompute_3loci.py's method and settings
(observed rows from the 9-cohort run's harmonized MR-MEGA inputs; imputed rows from the FIZI pipeline's step 05,
BETA/SE from Z with the effective N; METAL SCHEME STDERR, GC off, P = 2*norm.sf(|Z|); MR-MEGA --pc 3 --precalculated
on the 9-cohort run's axes). The 'observed cohorts only' scenario is written by recompute_3loci.py (MEN1_obs_*).

Usage:
  python men1_sensitivity_combos.py --meta-dir ../03_meta_analysis/results/all9_3pc_min2_v2       --fizi-dir results_3loci/05_filter_fizi --metal path/to/metal --mrmega path/to/MR-MEGA --out out
"""
import argparse
import csv
import gzip
import math
import os
import subprocess
import sys

from scipy.stats import norm

_ap = argparse.ArgumentParser(description="MEN1 (rs11231874) imputation scenarios")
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
COHORTS = ["lamr_3pc", "mex_dedup_v2_3pc", "mex123_dedup_v2_3pc", "clm_3pc", "yuc_3pc", "bentham", "julia", "fin", "wang"]
RUN_NAME = {"bentham": "bentham_eaffix", "julia": "julia_eaffix"}  # dataset names in the 9-cohort run
OBS_SRC = {c: os.path.join(R9, "analysis_mrmega_input", RUN_NAME.get(c, c) + ".txt") for c in COHORTS}
# effective N = 4 / (1/cases + 1/controls); article: Bentham 4,036 / 6,959, Julia 907 / 1,524, Wang 4,222 / 8,431
NEFF = {"bentham": 4 / (1 / 4036 + 1 / 6959), "julia": 4 / (1 / 907 + 1 / 1524), "wang": 4 / (1 / 4222 + 1 / 8431)}
FIZI_DS = {"bentham": "Bentham", "julia": "Julia", "wang": "Wang"}
# No sign correction with correctly labelled input files (see recompute_3loci.py and README.md, 'Allele labels').
SIGN_FIX = {"bentham": 1, "julia": 1, "wang": 1}
HDR = "MARKERNAME\tEA\tNEA\tEAF\tBETA\tSE\tCHROMOSOME\tPOSITION\tN\n"
RSID, GENE, CHR, POS, RID = "rs11231874", "MEN1", "11", "64578305", "r0002"
COMBOS = {"benthamjulia": ["bentham", "julia"], "wang": ["wang"], "benthamjuliawang": ["bentham", "julia", "wang"]}

axes = {}
for line in open(os.path.join(R9, "mds_axes", "axes.tsv")).read().splitlines()[1:]:
    d, *pcs = line.split("\t"); axes[d] = pcs


def observed():
    rows = {}
    for c in COHORTS:
        for line in open(OBS_SRC[c]):
            if line.startswith(RSID + "\t"):
                rows[c] = line if line.endswith("\n") else line + "\n"
                break
    return rows


def imputed(c):
    with gzip.open(f"{SSIMP}/{FIZI_DS[c]}/{RID}.filtered.tsv.gz", "rt") as fh:
        for d in csv.DictReader(fh, delimiter="\t"):
            if d["CHR"] == CHR and d["BP"] == POS and d["TYPE"] == "imputed":
                eaf, z = float(d["EAF"]), float(d["Z"]) * SIGN_FIX.get(c, 1)
                se = 1 / math.sqrt(2 * eaf * (1 - eaf) * NEFF[c]); b = z * se
                line = f"{RSID}\t{d['A_EFFECT']}\t{d['A_ALT']}\t{eaf}\t{b}\t{se}\t{CHR}\t{POS}\t{NEFF[c]}\n"
                return line, {"R2": float(d["R2.BLUP"]), "Z": z, "P": float(d["P"]), "EAF": eaf, "EA": d["A_EFFECT"]}
    sys.exit(f"{c}: MEN1 not in the filtered FIZI output")


def run(tag, rows):
    paths = {}
    for c in COHORTS:
        if c in rows:
            p = os.path.join(OUT, f"{tag}_{c}.txt"); open(p, "w").write(HDR + rows[c]); paths[c] = p
    s = ["MARKERLABEL MARKERNAME", "ALLELELABELS EA NEA", "EFFECTLABEL BETA", "STDERRLABEL SE", "FREQLABEL EAF",
         "AVERAGEFREQ ON", "MINMAXFREQ ON", "SCHEME STDERR", "GENOMICCONTROL OFF", ""]
    s += [f"PROCESS {paths[c]}" for c in COHORTS if c in paths]
    out = os.path.join(OUT, f"{tag}_metal")
    s += [f"OUTFILE {out} .tbl", "ANALYZE HETEROGENEITY", "QUIT", ""]
    sp = os.path.join(OUT, f"{tag}_metal.txt"); open(sp, "w").write("\n".join(s))
    subprocess.run([METAL, sp], capture_output=True, text=True)
    m = dict(zip(*[l.split("\t") for l in open(out + "1.tbl").read().splitlines()[:2]]))
    m["P_recalc"] = 2 * norm.sf(abs(float(m["Effect"]) / float(m["StdErr"])))
    fl = os.path.join(OUT, f"{tag}_filelist.txt")
    with open(fl, "w") as f:
        for c in COHORTS:
            if c in paths:
                f.write(paths[c] + " " + " ".join(axes[RUN_NAME.get(c, c)]) + "\n")
    prefix = os.path.join(OUT, f"{tag}_mrmega")
    r = subprocess.run([MRMEGA, "--qt", "-i", fl, "-o", prefix, "--pc", "3", "--precalculated"], capture_output=True, text=True)
    if not os.path.exists(prefix + ".result"):
        sys.exit(r.stdout + r.stderr)
    g = dict(zip(*[l.split("\t") for l in open(prefix + ".result").read().splitlines()[:2]]))
    return m, g


obs = observed()
for tag, imp in COMBOS.items():
    rows, info = dict(obs), {}
    for c in imp:
        rows[c], info[c] = imputed(c)
    m, g = run(f"MEN1_imp_{tag}", rows)
    rec = {"gene": GENE, "rsid": RSID, "chr": CHR, "pos": POS, "imputed_used": ",".join(imp),
           "imputed_info": "; ".join(f"{c}: {v}" for c, v in info.items()),
           "metal_A1": m["Allele1"], "metal_A2": m["Allele2"], "metal_effect": m["Effect"], "metal_se": m["StdErr"],
           "metal_P": m["P_recalc"], "metal_dir": m["Direction"], "metal_HetISq": m["HetISq"], "metal_HetPVal": m["HetPVal"],
           "mrmega_EA": g["EA"], "mrmega_beta0": g["beta_0"], "mrmega_se0": g["se_0"], "mrmega_P": g["P-value_association"],
           "mrmega_dir": g["Effects"], "mrmega_N": g["Ncohort"], "mrmega_anc_het_P": g["P-value_ancestry_het"],
           "mrmega_anc_het_chisq": g["chisq_ancestry_het"], "mrmega_res_het_P": g["P-value_residual_het"]}
    for c in imp:
        for k in ("P", "Z", "R2", "EAF", "EA"):
            rec[f"imp_{c}_{k}"] = info[c][k]
    with open(os.path.join(OUT, f"men1_sens_{tag}.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rec), delimiter="\t"); w.writeheader(); w.writerow(rec)
    print(f"{tag:17s} METAL P {m['P_recalc']:.3e} dir {m['Direction']} I2 {m['HetISq']} | "
          f"MR-MEGA P {float(g['P-value_association']):.3e} dir {g['Effects']} N {g['Ncohort']}")
