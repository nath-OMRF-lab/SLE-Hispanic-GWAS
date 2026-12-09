"""Build the two COLOC inputs from the locus table and the METAL-9 meta-analysis.

    python prepare_coloc_inputs.py <loci.tsv> <metal.result> <out_loci.txt> <out_gwas.tsv>

<loci.tsv>      tab-separated, header, columns: code  name  chr  start  end   (GRCh37 locus boundaries).
                The HLA locus (name "HLA_Region" or code "Loc-46") is left out.
<metal.result>  METAL output (tab-separated, header) of the 9-cohort meta-analysis; columns used by position:
                0 chromosome, 1 position, 3 effect allele, 4 other allele, 9 beta, 10 SE, 11 P
                (the column order of the METAL-9 file used in the article).
Writes
  <out_loci.txt>  chr  start  end  loci    (locus boundaries +/- 500 kb, start truncated at 0)
  <out_gwas.tsv>  chrom  pos  ea  nea  beta  se  p   (METAL-9 rows inside any window)

Same rule as the scripts used for the article (locus start/end +/- 500 kb; METAL-9 rows inside a window).
The MHC variants of loci near the HLA region are removed later, by Colocalization_PerGene_Locus.R.
"""
import csv
import sys

WIN = 500_000                       # article: locus boundaries +/- 500 kb
HLA = {"HLA_Region", "Loc-46"}      # article: the HLA locus is not tested

loci_in, metal, out_loci, out_gwas = sys.argv[1:5]
loci = []
for r in csv.DictReader(open(loci_in, encoding="utf-8"), delimiter="\t"):
    if r["name"] in HLA or r["code"] in HLA:
        print("HLA locus left out:", r["code"], r["name"])
        continue
    loci.append((int(r["chr"]), max(0, int(r["start"]) - WIN), int(r["end"]) + WIN, r["name"]))
print("non-HLA loci:", len(loci))
with open(out_loci, "w", newline="\n") as f:
    f.write("chr\tstart\tend\tloci\n")
    for locus in loci:
        f.write("%d\t%d\t%d\t%s\n" % locus)

bychr = {}
for c, s, e, _ in loci:
    bychr.setdefault(c, []).append((s, e))
n = 0
with open(metal) as fin, open(out_gwas, "w", newline="\n") as fo:
    next(fin)
    fo.write("chrom\tpos\tea\tnea\tbeta\tse\tp\n")
    for line in fin:
        p = line.split("\t", 12)
        try:
            c = int(p[0])
        except ValueError:
            continue
        if c not in bychr:
            continue
        pos = int(p[1])
        if any(s <= pos <= e for s, e in bychr[c]):
            fo.write(f"{c}\t{pos}\t{p[3]}\t{p[4]}\t{p[9]}\t{p[10]}\t{p[11]}\n")
            n += 1
print("GWAS rows written:", n)
