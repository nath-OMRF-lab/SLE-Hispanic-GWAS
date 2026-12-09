"""COLOC gene of each locus from the per-gene COLOC outputs of the 15 eQTL datasets.

    python select_coloc_gene.py <dir with *_pergene_coloc.tsv> <out.tsv>

Rule (article, Supplemental Methods; the same lines as in the gene-prioritization table builder used for the article):
  - a gene colocalizes in a dataset when H4 > 0.75, at least 10 variants overlap (nsnps) and the overlap contains a
    variant with GWAS P <= 1e-6 (minP_GWAS_overlap);
  - the COLOC gene of a locus is the gene that colocalizes in the most datasets, ties broken by the highest H4.
Gene key = eGeneName, or eGeneID when the name is empty. Loci with no colocalizing gene are written with gene "".
"""
import csv
import glob
import os
import sys

H4_THR, COLOC_MIN_SNPS, COLOC_MAX_GWAS_P = 0.75, 10, 1e-6   # article: H4 > 0.75, >= 10 variants, GWAS P <= 1e-6

indir, out = sys.argv[1:3]
coloc, coloc_ran = {}, set()   # locus -> gene -> [(dataset, H4, H3, nsnps)]
files = sorted(glob.glob(os.path.join(indir, "*_pergene_coloc.tsv")))
for f in files:
    ds = os.path.basename(f).replace("_pergene_coloc.tsv", "")
    for r in csv.DictReader(open(f), delimiter="\t"):
        coloc_ran.add(r["loci"])
        if float(r["H4"]) > H4_THR and int(r["nsnps"]) >= COLOC_MIN_SNPS and float(r["minP_GWAS_overlap"]) <= COLOC_MAX_GWAS_P:
            coloc.setdefault(r["loci"], {}).setdefault(r["eGeneName"] or r["eGeneID"], []).append(
                (ds, float(r["H4"]), float(r["H3"]), int(r["nsnps"])))
print(f"{len(files)} datasets, {len(coloc_ran)} loci tested, {len(coloc)} with a colocalizing gene")

with open(out, "w", newline="\n") as fo:
    fo.write("locus\tcoloc_gene\tmax_H4\tn_eqtl_datasets\tdatasets\tother_colocalizing_genes\n")
    for locus in sorted(coloc_ran):
        gs = coloc.get(locus)
        if not gs:
            fo.write(f"{locus}\t\t\t0\t\t\n")
            continue
        g = max(gs, key=lambda x: (len(gs[x]), max(y[1] for y in gs[x])))
        others = sorted((x for x in gs if x != g), key=lambda x: -len(gs[x]))
        fo.write(f"{locus}\t{g}\t{max(y[1] for y in gs[g]):.2f}\t{len(gs[g])}\t{','.join(y[0] for y in gs[g])}\t"
                 f"{', '.join(f'{x} ({len(gs[x])})' for x in others)}\n")
