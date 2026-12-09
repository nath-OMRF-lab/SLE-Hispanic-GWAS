"""Risk-allele frequencies at the lead SNPs of the local-ancestry loci (Results: frequency difference vs AMR/EUR OR;
Figure 3C). Writes la110_data.js, read by res10_localancestry_108loci.py (it was also the data file of an HTML explorer,
not included).

HIS_METAL=... EUR_SUMSTATS=... EAS_SUMSTATS=... python -I -X utf8 la110_viz_data.py <dir with local_ancestry_110loci.tsv>
  HIS_METAL     His-METAL result (METAL; columns MarkerName, Chromosome, Position, Allele1, Allele2, Freq1, Effect)
  EUR_SUMSTATS  Sakaue European summary statistics, harmonized (columns CHROM, POS, REF, ALT, AF)
  EAS_SUMSTATS  Wang East Asian summary statistics, harmonized (columns chrom, pos, ea, nea, eaf)
Per locus: local-ancestry result (la_110loci.py), and the frequency of the SLE risk allele of the lead SNP in
  - Hispanic/Latino cohorts: His-METAL Freq1 (metal_mrmega_results/hisp_yuc_3pc_min3_5cohort);
  - Europeans: Sakaue (UK Biobank + FinnGen) AF of ALT (gwas_summary_stats/external_cohorts/FIN.tsv);
  (East Asian frequencies: none; the Wang summary statistics carry no allele frequency.)
Risk allele = the allele with a positive His-METAL effect. Alleles are matched by position and allele letters
(strand-ambiguous A/T and C/G pairs are kept only when the letters match directly, and flagged). Writes la110_data.js.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

D = sys.argv[1]
la = pd.read_csv(os.path.join(D, "local_ancestry_110loci.tsv"), sep="\t")
la["chr"] = la["chr"].astype(int)
want = set(zip(la["chr"], la["lead_pos"].astype(int)))


def scan(path, cchr, cpos, **kw):
    out = []
    for ch in pd.read_csv(path, sep="\t", chunksize=2_000_000, low_memory=False, **kw):
        c = pd.to_numeric(ch[cchr].astype(str).str.replace("chr", ""), errors="coerce")
        k = pd.Series(list(zip(c.fillna(0).astype(int), pd.to_numeric(ch[cpos], errors="coerce").fillna(0).astype(int))), index=ch.index)
        out.append(ch[k.isin(want)].assign(_chr=c[k.isin(want)].astype(int), _pos=pd.to_numeric(ch[cpos], errors="coerce")[k.isin(want)].astype(int)))
    return pd.concat(out)


his = scan(os.environ["HIS_METAL"], "Chromosome", "Position")
fin = scan(os.environ["EUR_SUMSTATS"], "CHROM", "POS", usecols=["CHROM", "POS", "REF", "ALT", "AF"])
wang = scan(os.environ["EAS_SUMSTATS"], "chrom", "pos", usecols=["chrom", "pos", "ea", "nea", "eaf"])
AMB = {frozenset("AT"), frozenset("CG")}


def freq_of(allele, other, df, a_col, b_col, f_col):
    """frequency of `allele` in df (one row per position), matching alleles; None when absent or not matching"""
    if df.empty:
        return None
    for _, r in df.iterrows():
        a, b = str(r[a_col]).upper(), str(r[b_col]).upper()
        if (a, b) == (allele, other):
            return float(r[f_col])
        if (a, b) == (other, allele):
            return 1 - float(r[f_col])
    return None


rows = []
for _, r in la.iterrows():
    key = (r["chr"], int(r["lead_pos"]))
    h = his[(his["_chr"] == key[0]) & (his["_pos"] == key[1]) & (his["MarkerName"] == r["lead_snp"])]
    rec = {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in r.items()}
    rec["gene"] = r["label"].split("(")[-1].rstrip(")")
    if len(h):
        h = h.iloc[0]
        a1, a2 = h["Allele1"].upper(), h["Allele2"].upper()
        risk, other = (a1, a2) if h["Effect"] > 0 else (a2, a1)
        rec.update(risk_allele=risk, other_allele=other, his_or=float(np.exp(abs(h["Effect"]))),
                   f_his=float(h["Freq1"] if risk == a1 else 1 - h["Freq1"]),
                   f_eur=freq_of(risk, other, fin[(fin["_chr"] == key[0]) & (fin["_pos"] == key[1])], "ALT", "REF", "AF"),
                   f_eas=freq_of(risk, other, wang[(wang["_chr"] == key[0]) & (wang["_pos"] == key[1])], "ea", "nea", "eaf"),
                   ambiguous=frozenset((risk, other)) in AMB)
    rec = {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in rec.items()}      # JSON null, not NaN
    rows.append(rec)
CHR = [249.25, 243.2, 198.02, 191.15, 180.92, 171.12, 159.14, 146.36, 141.21, 135.53, 135.01, 133.85, 115.17, 107.35,
       102.53, 90.35, 81.2, 78.08, 59.13, 63.03, 48.13, 51.3]
CEN = [125.0, 93.3, 91.0, 50.4, 48.4, 61.0, 59.9, 45.6, 49.0, 40.2, 53.7, 35.8, 17.9, 17.6, 19.0, 36.6, 24.0, 17.2, 26.5,
       27.5, 13.2, 14.7]      # GRCh37 centromere midpoints (Mb, approximate)
data = {"loci": rows, "chr_len": CHR, "cen": CEN,
        "regions": [{"chr": 8, "start": 8.1, "end": 11.9, "label": "8p23.1 inversion (approx.)"},
                    {"chr": 6, "start": 25.0, "end": 34.0, "label": "MHC (not tested)"}],
        "bonf": 0.05 / int((la["class"] != "not tested (MHC)").sum())}
open(os.path.join(D, "la110_data.js"), "w", encoding="utf-8").write("window.LA = " + json.dumps(data, default=str) + ";\n")
n = sum(1 for r in rows if r.get("f_eur") is not None)
print(f"loci {len(rows)}; with Hispanic freq {sum(1 for r in rows if 'f_his' in r)}; European {n}; "
      f"East Asian {sum(1 for r in rows if r.get('f_eas') is not None)}")
cls = pd.DataFrame(rows)
cls["d"] = cls["f_his"] - cls["f_eur"]
print(cls.groupby("class")["d"].agg(["count", "mean", "median"]).round(3))
