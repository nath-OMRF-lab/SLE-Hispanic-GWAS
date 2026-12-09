#!/usr/bin/env python3
"""eQTLGen cis-eQTLs for COLOC with real effect sizes and standard errors. 2026-10-21.

Why: convert_eqtlgen_format.R set SE = |Z| / sqrt(-2 ln P) and beta = Z * SE. That SE has no relation to the sample
size (about 0.3-1, or 0.01 at P < 1e-300, instead of about 1/sqrt(N) = 0.006 for N = 31,684), so coloc.abf saw almost
no eQTL evidence (approximate Bayes factors shrunk towards 1) and eQTLGen colocalization was understated.

Now (the standard conversion for standardized expression, as eQTLGen's expression is normalized):
    beta = Z / sqrt(2 f (1 - f) (N + Z^2)),   SE = 1 / sqrt(2 f (1 - f) (N + Z^2))
with f = frequency of the assessed allele (eQTLGen AF file, 26,609 samples without FHS; AlleleB is the assessed allele)
and N = NrSamples of that SNP-gene pair. Same row filter as the old file (P < 0.005), same output columns.
Pairs whose SNP is missing from the AF file or whose alleles do not match it are dropped (counted in the log).

  python3 convert_eqtlgen_v2.py <full cis file .gz> <AF file .gz> <out.tsv>
"""
import gzip
import math
import sys

full, af_file, out = sys.argv[1:4]
PMAX = 0.005

af = {}
with gzip.open(af_file, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    i = {k: hdr.index(k) for k in ("SNP", "AlleleA", "AlleleB", "AlleleB_all")}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        try:
            af[f[i["SNP"]]] = (f[i["AlleleA"]], f[i["AlleleB"]], float(f[i["AlleleB_all"]]))
        except ValueError:
            pass
print(f"AF file: {len(af):,} SNPs", flush=True)

n_in = n_keep = n_noaf = n_mismatch = n_p = 0
with gzip.open(full, "rt") as fh, open(out, "w") as fo:
    hdr = fh.readline().rstrip("\n").split("\t")
    c = {k: hdr.index(k) for k in ("Pvalue", "SNP", "SNPChr", "SNPPos", "AssessedAllele", "OtherAllele", "Zscore", "Gene",
                                   "GeneSymbol", "NrSamples", "FDR")}
    fo.write("chr\tpos\trsID\teGeneID\teGeneName\tbeta_eQTL\tSE_eQTL\tpval_eQTL\tFDR_eQTL\n")
    for line in fh:
        n_in += 1
        f = line.rstrip("\n").split("\t")
        p = float(f[c["Pvalue"]])
        if p >= PMAX:
            n_p += 1
            continue
        a = af.get(f[c["SNP"]])
        if a is None:
            n_noaf += 1
            continue
        ea = f[c["AssessedAllele"]]
        if ea == a[1] and f[c["OtherAllele"]] == a[0]:
            fr = a[2]
        elif ea == a[0] and f[c["OtherAllele"]] == a[1]:
            fr = 1 - a[2]
        else:
            n_mismatch += 1
            continue
        if not 0 < fr < 1:
            n_mismatch += 1
            continue
        z, n = float(f[c["Zscore"]]), float(f[c["NrSamples"]])
        se = 1 / math.sqrt(2 * fr * (1 - fr) * (n + z * z))
        fo.write(f"chr{f[c['SNPChr']]}\t{f[c['SNPPos']]}\t{f[c['SNP']]}\t{f[c['Gene']]}\t{f[c['GeneSymbol']]}\t"
                 f"{z * se:.6g}\t{se:.6g}\t{f[c['Pvalue']]}\t{f[c['FDR']]}\n")
        n_keep += 1
        if n_in % 20_000_000 == 0:
            print(f"  {n_in:,} read, {n_keep:,} kept", flush=True)
print(f"pairs read {n_in:,}; P >= {PMAX}: {n_p:,}; SNP not in AF file: {n_noaf:,}; allele mismatch / monomorphic: "
      f"{n_mismatch:,}; written {n_keep:,}", flush=True)
