#!/usr/bin/env python3
"""r2 / D' between our novel-locus leads and the lead SNPs of Khunsriraksakul et al. 2023 (Nat Commun 14:668) nearby,
in the merged genotype panel of the 8,484 Hispanic/Latino individuals (GRCh37). Compute node, plink 1.9.
pairs.tsv: label  chr  pos_a  pos_b      -> pair_ld.tsv
(pairs.tsv = results/hits_for_ld.tsv written by prior_reports.py, copied here)
  python3 pair_ld.py <panel prefix>
"""
import csv
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
PANEL = sys.argv[1]  # PLINK prefix of the merged Hispanic/Latino genotype panel (8,484 individuals, GRCh37); was a hard-coded cluster path
pairs = list(csv.reader(open(os.path.join(HERE, "pairs.tsv")), delimiter="\t"))
want = {(c, p) for _, c, a, b in pairs for p in (a, b)}
ids = {}
with open(PANEL + ".bim") as f:
    for line in f:
        c, sid, _, pos = line.split()[:4]
        if (c, pos) in want:
            ids.setdefault((c, pos), sid)
out = []
for lab, c, a, b in pairs:
    ia, ib = ids.get((c, a)), ids.get((c, b))
    if not (ia and ib):
        out.append([lab, c, a, b, ia or "absent", ib or "absent", "", ""])
        continue
    pre = os.path.join(HERE, "pair_" + lab)
    subprocess.run(f"plink --bfile {PANEL} --ld {ia} {ib} --allow-no-sex --out {pre} > /dev/null", shell=True)
    txt = open(pre + ".log").read()
    r2 = txt.split("R-sq = ")[1].split()[0] if "R-sq = " in txt else ""
    dp = txt.split("D' = ")[1].split()[0] if "D' = " in txt else ""
    out.append([lab, c, a, b, ia, ib, r2, dp])
with open(os.path.join(HERE, "pair_ld.tsv"), "w") as f:
    f.write("label\tchr\tpos_ours\tpos_theirs\tid_ours\tid_theirs\tr2\tdprime\n")
    for r in out:
        f.write("\t".join(r) + "\n")
print(open(os.path.join(HERE, "pair_ld.tsv")).read())
