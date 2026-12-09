"""Evidence extracts for the local-ancestry results at the tested loci (author, 2026-11-04; 106 tested loci of the 107-locus set:
only the HLA locus Loc-46 excluded; file names keep "la108" from the first run so evidence links stay valid).

python -I -X utf8 res10_localancestry_108loci.py <LA dir> <out dir>
<LA dir> holds local_ancestry_110loci.tsv, la110_data.js and la_scan_all.tsv.
Source: local_ancestry_110loci.tsv (la_110loci.py; Tractor haplotype counts, logistic
regression SLE ~ hap_AMR + hap_EUR + 10 PCs; AMR vs EUR OR = exp(bA - bE), Wald P) and la110_data.js (risk-allele
frequencies: His-METAL Freq1; Europeans = Sakaue summary statistics AF).
Writes in <out dir>:
  res10_la108_significant.tsv  the loci with P < 0.05/n tested (article: 18 loci, P < 0.05/106), with their region
  res10_la108_regions.tsv      regions: significant loci of the same direction within 10 Mb on one chromosome merged
  res10_la108_summary.tsv      counts and thresholds (class counts, novel loci, regions, MS4A14 vs threshold, frequency r)
  res10_la108_frequency.tsv    risk-allele frequency His vs European per tested locus
  res10_la108_scan.tsv         genome scan summary (markers, MHC peak, lowest P outside the MHC; la_scan_all.tsv)
"""
import json
import os
import sys

import numpy as np
import pandas as pd

LA, MD = sys.argv[1], sys.argv[2]
os.makedirs(MD, exist_ok=True)
d = pd.read_csv(os.path.join(LA, "local_ancestry_110loci.tsv"), sep="\t")
tested = d[d["class"] != "not tested (MHC)"]
thr = 0.05 / len(tested)
sig = tested[tested["LA_AMRvsEUR_P"] < thr].sort_values(["chr", "lead_pos"]).copy()
assert set(sig["class"]) == {"AMR-risk", "EUR-risk"}
reg, rid = [], []
for _, r in sig.iterrows():
    if reg and reg[-1]["chr"] == r["chr"] and r["lead_pos"] - reg[-1]["end"] <= 10_000_000 and reg[-1]["class"] == r["class"]:
        reg[-1]["end"] = r["lead_pos"]
        reg[-1]["loci"].append(r["label"])
    else:
        reg.append({"chr": int(r["chr"]), "start": int(r["lead_pos"]), "end": int(r["lead_pos"]), "class": r["class"], "loci": [r["label"]]})
    rid.append(len(reg))
sig["region"] = rid
R = pd.DataFrame([{"region": i + 1, "chr": x["chr"], "start_bp": x["start"], "end_bp": x["end"], "higher_risk": x["class"],
                   "n_loci": len(x["loci"]), "loci": ", ".join(x["loci"])} for i, x in enumerate(reg)])
cols = ["code", "label", "known_novel", "chr", "lead_snp", "lead_pos", "class", "LA_AMRvsEUR_OR", "LA_AMRvsEUR_lo",
        "LA_AMRvsEUR_hi", "LA_AMRvsEUR_P", "LA_AMR_OR", "LA_EUR_OR", "AMR_hap_freq", "region"]
# 2026-11-07 (author): OR of the higher-risk haplotype (AMR vs EUR at AMR-risk loci; EUR vs AMR = 1/OR, CI inverted)
amr = sig["LA_AMRvsEUR_OR"] >= 1
sig["higher_risk_haplotype"] = amr.map({True: "AMR", False: "EUR"})
sig["risk_OR"] = sig["LA_AMRvsEUR_OR"].where(amr, 1 / sig["LA_AMRvsEUR_OR"]).round(3)
sig["risk_OR_lo"] = sig["LA_AMRvsEUR_lo"].where(amr, 1 / sig["LA_AMRvsEUR_hi"]).round(3)
sig["risk_OR_hi"] = sig["LA_AMRvsEUR_hi"].where(amr, 1 / sig["LA_AMRvsEUR_lo"]).round(3)
cols += ["higher_risk_haplotype", "risk_OR", "risk_OR_lo", "risk_OR_hi"]
sig[cols].to_csv(os.path.join(MD, "res10_la108_significant.tsv"), sep="\t", index=False)
R.to_csv(os.path.join(MD, "res10_la108_regions.tsv"), sep="\t", index=False)
viz = json.loads(open(os.path.join(LA, "la110_data.js"), encoding="utf-8").read().split("=", 1)[1].rstrip().rstrip(";"))
F = pd.DataFrame(viz["loci"])
F = F[(F["class"] != "not tested (MHC)") & F["f_his"].notna() & F["f_eur"].notna()][
    ["code", "label", "class", "risk_allele", "f_his", "f_eur", "LA_AMRvsEUR_OR"]]
F["diff_his_minus_eur"] = F["f_his"] - F["f_eur"]
F.to_csv(os.path.join(MD, "res10_la108_frequency.tsv"), sep="\t", index=False)
r_freq = np.corrcoef(F["f_his"], F["f_eur"])[0, 1]
r_diff = np.corrcoef(F["diff_his_minus_eur"], np.log(F["LA_AMRvsEUR_OR"]))[0, 1]
ms = d.loc[d["code"] == "Loc-70", "LA_AMRvsEUR_P"].iloc[0]
rows = [("tested loci (Loc-46, HLA, not tested)", len(tested)), ("Bonferroni threshold 0.05/n", f"{thr:.3e}"),
        ("AMR-risk loci", int((sig["class"] == "AMR-risk").sum())), ("EUR-risk loci", int((sig["class"] == "EUR-risk").sum())),
        ("significant loci", len(sig)), ("regions (same direction, within 10 Mb)", len(R)),
        ("regions with more than one locus", int((R["n_loci"] > 1).sum())),
        ("novel loci significant", ", ".join(sig.loc[sig["known_novel"] == "novel", "label"])),
        ("suggestive AMR loci (P < 0.05)", int((tested["class"] == "suggestive AMR").sum())),
        ("suggestive EUR loci (P < 0.05)", int((tested["class"] == "suggestive EUR").sum())),
        ("no difference", int((tested["class"] == "no difference").sum())),
        ("Loc-70 (MS4A14) P", f"{ms:.4e}"), ("Loc-70 below threshold", bool(ms < thr)),
        ("Loc-48 (PXT1) P", f"{d.loc[d['code'] == 'Loc-48', 'LA_AMRvsEUR_P'].iloc[0]:.2e}"),
        ("Loc-67 (PCGF5) P", f"{d.loc[d['code'] == 'Loc-67', 'LA_AMRvsEUR_P'].iloc[0]:.2f}"),
        ("loci with both risk-allele frequencies", len(F)), ("Pearson r, frequency His vs European", f"{r_freq:.2f}"),
        ("Pearson r, frequency difference vs log AMR/EUR OR", f"{r_diff:.2f}"),
        ("AMR-risk loci with higher risk-allele frequency in His", f"{int((F.loc[F['class'] == 'AMR-risk', 'diff_his_minus_eur'] > 0).sum())} of {int((F['class'] == 'AMR-risk').sum())}"),
        ("EUR-risk loci with lower risk-allele frequency in His", f"{int((F.loc[F['class'] == 'EUR-risk', 'diff_his_minus_eur'] < 0).sum())} of {int((F['class'] == 'EUR-risk').sum())}"),
        ("median frequency difference, AMR-risk", f"{F.loc[F['class'] == 'AMR-risk', 'diff_his_minus_eur'].median():+.2f}"),
        ("median frequency difference, EUR-risk", f"{F.loc[F['class'] == 'EUR-risk', 'diff_his_minus_eur'].median():+.2f}")]
pd.DataFrame(rows, columns=["item", "value"]).to_csv(os.path.join(MD, "res10_la108_summary.tsv"), sep="\t", index=False)
for k, v in rows:
    print(f"{k}: {v}")
print(R.to_string(index=False))

# ---- markers and genome scan (la_scan_all.tsv: markers every 10 kb in the RFMix regions, one per 10-kb bin)
S = pd.read_csv(os.path.join(LA, "la_scan_all.tsv"), sep="\t", usecols=["CHROM", "POS", "P_AMRvsEUR", "OR_AMRvsEUR", "lo", "hi"])
mhc = S[(S["CHROM"] == 6) & S["POS"].between(25_000_000, 34_000_000)]
off = S[~((S["CHROM"] == 6) & S["POS"].between(25_000_000, 34_000_000))]
m = mhc.loc[mhc["P_AMRvsEUR"].idxmin()]
scan = [("scan markers", len(S)), ("scan chromosomes", S["CHROM"].nunique()),
        (f"scan markers with P < {thr:.3g}", int((S["P_AMRvsEUR"] < thr).sum())),
        ("MHC peak position (chr6, bp)", int(m["POS"])), ("MHC peak P", f"{m['P_AMRvsEUR']:.1e}"),
        ("MHC peak OR (AMR vs EUR)", f"{m['OR_AMRvsEUR']:.2f}"),
        ("MHC peak OR of the higher-risk EUR haplotype (EUR vs AMR, 95% CI)",
         f"{1 / m['OR_AMRvsEUR']:.2f} ({1 / m['hi']:.2f}-{1 / m['lo']:.2f})"),
        ("lowest P outside the MHC", f"{off['P_AMRvsEUR'].min():.1e}"),
        ("loci tested at a marker other than the lead SNP", int((tested["la_dist_bp"].abs() > 0).sum())),
        ("largest marker distance (bp)", int(tested["la_dist_bp"].abs().max())),
        ("RFMix runs: loci per run", "; ".join(f"{k} {v}" for k, v in tested["source"].value_counts().items()))]
pd.DataFrame(scan, columns=["item", "value"]).to_csv(os.path.join(MD, "res10_la108_scan.tsv"), sep="\t", index=False)
for k, v in scan:
    print(f"{k}: {v}")

