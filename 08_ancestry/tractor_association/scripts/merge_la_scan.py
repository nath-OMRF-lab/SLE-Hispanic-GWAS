"""Merge the per-(run, chromosome) local-ancestry scan tables of la_scan.py into la_scan_all.tsv (Figure 3B input).

python merge_la_scan.py <scan dir with <run>.chr<c>.tsv> <out dir>
A 10-kb bin inferred in two RFMix runs is kept once: the run listed first in ORDER (windows, wc1116, wc6, rest110).
(The data-merging lines of the Figure 3B plotting script manhattan_la_scan_or.py, without the plot.)
"""
import glob
import os
import sys

import pandas as pd

SCAN, D = sys.argv[1], sys.argv[2]
ORDER = ["windows", "wc1116", "wc6", "rest110"]
s = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(os.path.join(SCAN, "*.chr*.tsv")))], ignore_index=True)
s["rank"] = s["src"].map({k: i for i, k in enumerate(ORDER)})
s["bin"] = s["POS"] // 10000
s = s.sort_values(["CHROM", "bin", "rank"]).drop_duplicates(["CHROM", "bin"]).reset_index(drop=True)
s.to_csv(os.path.join(D, "la_scan_all.tsv"), sep="\t", index=False)
print(f"{len(s)} markers on {s['CHROM'].nunique()} chromosomes")
