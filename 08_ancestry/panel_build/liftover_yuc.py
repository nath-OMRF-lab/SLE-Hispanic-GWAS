#!/usr/bin/env python3
"""GRCh38 -> GRCh37 position liftover of a PLINK .bim with pyliftover and the UCSC hg38ToHg19 chain
(the tool and chain used for the YUC GWAS summary statistics).
A variant is kept only if it maps to exactly one GRCh37 position on the same chromosome on the + strand;
alleles are not changed here (the GRCh37 FASTA check in harmonize_to_fasta.py follows).
Outputs <out>.newpos (ID pos37), <out>.exclude (IDs), <out>.summary.tsv"""
import argparse
from pyliftover import LiftOver

ap = argparse.ArgumentParser()
ap.add_argument("--bim", required=True)
ap.add_argument("--chain", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
lo = LiftOver(a.chain)
cnt = {"input": 0, "unmapped": 0, "multiple_hits": 0, "other_chromosome": 0, "minus_strand": 0, "lifted": 0}
with open(a.bim) as f, open(a.out + ".newpos", "w") as fn, open(a.out + ".exclude", "w") as fe:
    for line in f:
        c, vid, cm, pos, a1, a2 = line.split()
        cnt["input"] += 1
        hits = lo.convert_coordinate("chr" + c, int(pos) - 1)
        if not hits:
            k = "unmapped"
        elif len(hits) > 1:
            k = "multiple_hits"
        elif hits[0][0] != "chr" + c:
            k = "other_chromosome"
        elif hits[0][2] != "+":
            k = "minus_strand"
        else:
            k = "lifted"
        cnt[k] += 1
        if k == "lifted":
            fn.write(f"{vid}\t{hits[0][1] + 1}\n")
        else:
            fe.write(vid + "\n")
with open(a.out + ".summary.tsv", "w") as f:
    for k, v in cnt.items():
        f.write(f"{k}\t{v}\n")
print(cnt)
