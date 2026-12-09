#!/usr/bin/env python
"""Allele-frequency fix for the Bentham et al. 2015 summary statistics (Supplemental Methods, 'Allele frequencies').

In the Bentham and Julia files, the column labelled as the effect-allele frequency gives the frequency of the OTHER
allele (Bentham's matched one minus Sakaue's at 99.9% of informative variants, Julia's at 100%). MR-MEGA's ancestry
axes are computed from allele frequencies, so one minus the reported value is used. Betas and standard errors refer to
the stated effect allele and are not changed (METAL is unaffected).

- Bentham: this script writes a copy of the file with `effect_allele_frequency` replaced by 1 - value
  (dataset `bentham_eaffix` in config/data.example.yaml points at the copy).
- Julia: the file has both effect_allele_freq and other_allele_freq; the frequency of the effect allele is in
  other_allele_freq, so dataset `julia_eaffix` only maps `eaf` to that column (no file change, no script needed).

Usage:
    python scripts/fix_eaf_bentham_julia.py --in path/to/bentham.tsv --out path/to/bentham_eafcorrected.tsv
"""
import argparse

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--in", dest="src", required=True, help="Bentham summary statistics (tab-separated, GWAS-SSF columns)")
ap.add_argument("--out", dest="dst", required=True, help="output file with effect_allele_frequency = 1 - reported")
ap.add_argument("--column", default="effect_allele_frequency", help="frequency column to replace")
args = ap.parse_args()

with open(args.src, encoding="utf-8") as fi, open(args.dst, "w", encoding="utf-8", newline="\n") as fo:
    hdr = fi.readline().rstrip("\n").split("\t")
    k = hdr.index(args.column)
    fo.write("\t".join(hdr) + "\n")
    n = 0
    for line in fi:
        p = line.rstrip("\n").split("\t")
        try:
            p[k] = f"{1 - float(p[k]):.6g}"
        except ValueError:
            pass  # NA / empty stays as is
        fo.write("\t".join(p) + "\n")
        n += 1
print(f"wrote {args.dst}: {n} rows")
