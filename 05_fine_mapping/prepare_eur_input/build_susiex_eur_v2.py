#!/usr/bin/env python
"""SuSiEx European input (susiexSNAKmake gwas/eur.tsv): correct the strand of palindromic SNPs, 2026-10-06.

The published eur.tsv is a two-stage fixed-effect METAL: stage 1 Bentham + Julia, stage 2 + FinnGen (FinnGen used only at
MAF >= 0.01; direction = 2 characters, stage 1 then FinnGen). A full rebuild from mrmegask target EUR_all_v2 does not
reproduce it (that run keeps rare FinnGen SNPs), so the old file is patched in place, at palindromic (A/T, C/G) SNPs only.

At every palindromic row the old value is first explained: the per-cohort combination (each of Bentham / Julia / FinnGen
as reported or sign-flipped; FinnGen only where the old row used it) whose inverse-variance estimate reproduces the old
beta within the rounding of the published values. That shows two strand errors in the old build:
  * Bentham entered as reported, including its 2.3% strand-flipped palindromic SNPs (mrmegask ambiguous_strand:
    resolve_eaf flips those and drops its uncheckable mid-frequency ones);
  * Julia (and at ~120 SNPs FinnGen) entered sign-flipped at some palindromic SNPs -- Julia and FinnGen are on the
    reference strand (cohort flip rate 0.0 / 3e-5 against 1000 Genomes EUR), so those flips were errors.
Rows recomputed: palindromic rows where the old build flipped a cohort, or where Bentham's strand fix applies. New value:
stage 1 = IVW(corrected Bentham, Julia as reported), stage 2 = IVW(stage 1, FinnGen as reported where the old row used
it); heterogeneity over the stage-2 inputs as METAL does. Rows that need a fix but whose old value could not be explained,
or that are left with no cohort, are removed. Every other row is unchanged. The old file is archived to
<eur dir>/pre_2026-10-06_bentham_strand/ first. --apply to write.
  python build_susiex_eur_v2.py <mrmegask results dir> <eur.tsv> [--apply]
<mrmegask results dir> holds the harmonized per-cohort files of the meta-analysis pipeline (03_meta_analysis):
  all9_3pc_min2_eaffix/analysis_harmonized/bentham_eaffix.tsv   (Bentham as reported)
  EUR_all_v2/analysis_harmonized/{bentham_eaffix,julia_eaffix,fin}.tsv   (Bentham strand-resolved, Julia, FinnGen/Sakaue)
(public release: the two paths were hard-coded in the original run; now arguments)
"""
import itertools
import os
import shutil
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

_args = [a for a in sys.argv[1:] if a != "--apply"]
R, OLD = _args[0], _args[1]
GW = os.path.dirname(os.path.abspath(OLD))
ARCH = os.path.join(GW, "pre_2026-10-06_bentham_strand")
HC = ["chr", "pos", "effect_allele", "other_allele", "beta", "se"]
PAL = {("a", "t"), ("t", "a"), ("c", "g"), ("g", "c")}


def harm(path):
    d = pd.read_csv(path, sep="\t", usecols=HC, dtype={"chr": str})
    d["effect_allele"] = d.effect_allele.str.lower()
    d["other_allele"] = d.other_allele.str.lower()
    d["pos"] = d.pos.astype(np.int64)
    return d[~d.duplicated(["chr", "pos"], keep=False)]


B0 = harm(os.path.join(R, "all9_3pc_min2_eaffix", "analysis_harmonized", "bentham_eaffix.tsv"))  # as reported
B1 = harm(os.path.join(R, "EUR_all_v2", "analysis_harmonized", "bentham_eaffix.tsv"))            # strand-corrected
J = harm(os.path.join(R, "EUR_all_v2", "analysis_harmonized", "julia_eaffix.tsv"))
F = harm(os.path.join(R, "EUR_all_v2", "analysis_harmonized", "fin.tsv"))

raw = pd.read_csv(OLD, sep="\t", dtype=str, keep_default_na=False)
pal = np.array([(x, y) in PAL for x, y in zip(raw.ea, raw.nea)])
o = raw.loc[pal, ["chrom", "pos", "ea", "nea", "beta", "se", "direction"]].copy()
o["pos"] = pd.to_numeric(o.pos).astype(np.int64)
o["beta"], o["se"] = pd.to_numeric(o.beta), pd.to_numeric(o.se)
print(f"old rows {len(raw):,}; palindromic {len(o):,}")


def aligned(d, p):
    m = o[["chrom", "pos", "ea", "nea"]].merge(d, left_on=["chrom", "pos"], right_on=["chr", "pos"], how="left")
    s = np.where((m.effect_allele == m.ea) & (m.other_allele == m.nea), 1.0,
                 np.where((m.effect_allele == m.nea) & (m.other_allele == m.ea), -1.0, np.nan))
    o[p + "b"], o[p + "s"] = s * m.beta.values, np.where(np.isnan(s), np.nan, m.se.values)


for p, d in (("B", B0), ("N", B1), ("J", J), ("F", F)):
    aligned(d, p)
o.loc[o.direction.str[1] == "?", ["Fb", "Fs"]] = np.nan


def ivw(parts):
    num = np.zeros(len(o)); den = np.zeros(len(o))
    for b, s in parts:
        b, s = np.asarray(b, dtype=float), np.asarray(s, dtype=float)
        w = np.where(np.isnan(s) | np.isnan(b), 0.0, 1 / s ** 2)
        num += np.where(w > 0, w * np.nan_to_num(b), 0.0); den += w
    return num / np.where(den > 0, den, np.nan), np.sqrt(1 / np.where(den > 0, den, np.nan))


# 1. explain each old palindromic row
combo = np.full(len(o), "", dtype=object)
for sb, sj, sf in itertools.product((1, -1), repeat=3):   # as-reported first, so it wins ties
    b, _ = ivw([(sb * o.Bb, o.Bs), (sj * o.Jb, o.Js), (sf * o.Fb, o.Fs)])
    ok = (np.abs(b - o.beta.values) < 2e-4 + 2e-3 * np.abs(o.beta.values)) & (combo == "")
    combo[ok] = f"B{'+-'[sb < 0]}J{'+-'[sj < 0]}F{'+-'[sf < 0]}"
o["combo"] = combo
b_changed = (o.Bb.notna() & (o.Nb.isna() | (np.sign(o.Nb) != np.sign(o.Bb)))).values
flipped_old = ((o.combo != "") & (o.combo != "B+J+F+")).values
print(f"explained: {int((o.combo != '').sum()):,} of {len(o):,} ({100 * (o.combo != '').mean():.2f}%)")
for c, n in o.combo[flipped_old].value_counts().items():
    print(f"   old build flipped a cohort: {c}  {n:,}")
jf = (o.combo.str[3] == "-").values
print(f"Julia flipped in the old build at {int(jf.sum()):,} rows; of those, Bentham strand-flipped by the fix at "
      f"{int((jf & b_changed & o.Nb.notna().values).sum()):,}, Bentham dropped by the fix (mid-frequency) at "
      f"{int((jf & o.Nb.isna().values & o.Bb.notna().values).sum()):,}")
print(f"Bentham changed by the strand fix at {int(b_changed.sum()):,} rows")

target = flipped_old | b_changed
explained = (o.combo != "").values
redo = target & explained
remove_unexpl = target & ~explained
# 2. recompute
b1, s1 = ivw([(o.Nb, o.Ns), (o.Jb, o.Js)])
b, s = ivw([(b1, s1), (o.Fb, o.Fs)])
has1, hasF = ~np.isnan(b1), ~np.isnan(o.Fb.values)
k2 = has1.astype(int) + hasF.astype(int)
q = np.where(has1, (b1 - b) ** 2 / s1 ** 2, 0) + np.where(hasF, (o.Fb.values - b) ** 2 / o.Fs.values ** 2, 0)
df = np.maximum(k2 - 1, 0)
remove_empty = redo & np.isnan(b)
redo &= ~np.isnan(b)

out = raw.copy()
ix = o.index.values
sel = ix[redo]
r = redo
out.loc[sel, "beta"] = [f"{v:.4f}" for v in b[r]]
out.loc[sel, "se"] = [f"{v:.4f}" for v in s[r]]
out.loc[sel, "p"] = [f"{v:.4g}" for v in 2 * norm.sf(np.abs(b[r] / s[r]))]
sgn = lambda v: "?" if np.isnan(v) else ("+" if v > 0 else "-")
out.loc[sel, "direction"] = [sgn(x) + sgn(y) for x, y in zip(b1[r], o.Fb.values[r])]
out.loc[sel, "het_chisq"] = [f"{v:.3f}" for v in q[r]]
out.loc[sel, "het_df"] = [str(v) for v in df[r]]
out.loc[sel, "het_isq"] = [f"{100 * (qq - d) / qq:.1f}" if d > 0 and qq > d else "0" for qq, d in zip(q[r], df[r])]
out.loc[sel, "het_pval"] = [f"{chi2.sf(qq, d):.4g}" if d > 0 else "1" for qq, d in zip(q[r], df[r])]
out = out.drop(index=np.concatenate([ix[remove_unexpl], ix[remove_empty]]))
rev = int((np.sign(b[r]) != np.sign(o.beta.values[r])).sum())
print(f"recomputed {int(r.sum()):,} rows (effect sign reversed at {rev:,}); removed {int(remove_empty.sum()):,} with no cohort "
      f"left and {int(remove_unexpl.sum()):,} needing a fix whose old value could not be explained; rows {len(raw):,} -> {len(out):,}")
o.assign(new_beta=np.where(redo, b, np.nan), new_se=np.where(redo, s, np.nan), recomputed=redo,
         removed=remove_empty | remove_unexpl).loc[target].to_csv(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "susiex_eur_v2_changed_rows.tsv.gz"), sep="\t", index=False)
if "--apply" in sys.argv:
    os.makedirs(ARCH, exist_ok=True)
    if not os.path.exists(os.path.join(ARCH, "eur.tsv")):
        shutil.copy2(OLD, os.path.join(ARCH, "eur.tsv"))
    out.to_csv(OLD, sep="\t", index=False)
    print("wrote", OLD)
