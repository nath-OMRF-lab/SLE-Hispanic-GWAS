#!/usr/bin/env python3
"""Replace the YUC .fam written from the imputed .psam (IID = YUC_<id>) by the rows of the YUC GWAS input fam
(FID YUC, IID <id>, sex, phenotype). Also reports agreement of the psam phenotype with the GWAS fam.
usage: fix_yuc_fam.py <panel_yuc.fam> <gwas_raw.fam> <psam> <out.fam>"""
import sys

panel_fam, gwas_fam, psam, out = sys.argv[1:5]
g = {}
for l in open(gwas_fam):
    f = l.split()
    g["%s_%s" % (f[0], f[1])] = f
ps = {}
for l in open(psam):
    if l.startswith("#"):
        hdr = l[1:].split()
        continue
    f = dict(zip(hdr, l.split()))
    ps[f["IID"]] = f
rows, bad, phe_mis = [], [], 0
for l in open(panel_fam):
    f = l.split()
    iid = f[1]
    if iid not in g:
        bad.append(iid)
        continue
    rows.append(" ".join(g[iid]))
    if ps[iid].get("PHENO1") != g[iid][5]:
        phe_mis += 1
if bad:
    sys.exit("unmatched YUC samples: %s" % bad[:10])
open(out, "w").write("\n".join(rows) + "\n")
print("YUC fam rows written:", len(rows), "; psam PHENO1 differing from GWAS fam phenotype:", phe_mis)
