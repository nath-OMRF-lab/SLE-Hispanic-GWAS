#!/usr/bin/env python3
"""Coding-SNP LD search, cluster step (2026-11-05). Runs on a compute node (plink 1.9 module).
For every locus of leads.tsv (the 107-locus master: code, lead SNP and GRCh37 position), find the lead in the merged
genotype panel of the 8,484 association-analysis individuals (Hispanic_fullyuc_8484, GRCh37, SNVs, IDs chr:pos:ref:alt);
a lead absent from the panel is replaced by the locus's alternative SNV (alt_snp / alt_pos) and flagged.
Then plink --r2 dprime with-freqs between each lead and every panel SNV within +/-1 Mb (--ld-window-kb 1000), keeping
pairs with r2 >= 0.6 (the 0.7 and 0.8 tiers are subsets).
Outputs (this folder): leads_panel.tsv, leads.snplist, ld_r2_0.6.ld, plink.log
  python3 ld_partners.py <panel prefix>   (leads.tsv in this folder)
"""
import csv
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
PANEL = sys.argv[1]  # PLINK prefix of the merged Hispanic/Latino genotype panel (8,484 individuals, GRCh37); was a hard-coded cluster path
leads = list(csv.DictReader(open(os.path.join(HERE, "leads.tsv")), delimiter="\t"))
want = {}
for r in leads:
    want.setdefault((r["chr"], r["lead_pos"]), []).append(("lead", r["code"]))
    want.setdefault((r["chr"], r["alt_pos"]), []).append(("alt", r["code"]))
found = {}
with open(PANEL + ".bim") as f:
    for line in f:
        c, sid, _, pos, a1, a2 = line.split()
        if (c, pos) in want:
            for kind, code in want[(c, pos)]:
                found.setdefault((kind, code), []).append(sid)
out = []
for r in leads:
    ids = found.get(("lead", r["code"]), [])
    use, src = (ids[0], "lead") if ids else ((found.get(("alt", r["code"]), [None])[0]), "alternative SNV (lead not in panel)")
    out.append({**r, "panel_id": use or "", "panel_source": src if use else "not in panel", "n_ids_at_pos": len(ids)})
with open(os.path.join(HERE, "leads_panel.tsv"), "w") as f:
    w = csv.DictWriter(f, list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
with open(os.path.join(HERE, "leads.snplist"), "w") as f:
    f.write("\n".join(sorted({r["panel_id"] for r in out if r["panel_id"]})) + "\n")
print(sum(1 for r in out if r["panel_source"] == "lead"), "leads in panel;",
      [r["code"] for r in out if r["panel_source"] != "lead"], "use the alternative SNV or are missing")
cmd = (f"plink --bfile {PANEL} --r2 dprime with-freqs --ld-snp-list {HERE}/leads.snplist --ld-window-kb 1000 "
       f"--ld-window 999999 --ld-window-r2 0.6 --allow-no-sex --threads 4 --memory 12000 --out {HERE}/ld_r2_0.6")
print(cmd, flush=True)
subprocess.run(cmd, shell=True, check=True)
print("done")
