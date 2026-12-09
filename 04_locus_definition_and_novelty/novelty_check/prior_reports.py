#!/usr/bin/env python
"""Were the 12 novel loci reported before? (2026-11-06)

Sources
  1. NHGRI-EBI GWAS Catalog, every association with systemic lupus erythematosus (MONDO_0007915), REST API v2
     (downloaded pages in <catalog dir>, a_*.json), with study publication dates;
  2. Khunsriraksakul et al. 2023, Nat Commun 14:668 (doi 10.1038/s41467-023-36306-5): Table 1 (16 replicable novel loci),
     Supplementary Data 2 (249 LD-pruned loci) and 3 (106 distance-based loci, 'Novel' flag), <khun dir>/MOESM5/6.xlsx.
Positions: rsID -> GRCh37 with the Ensembl GRCh37 REST API (cached in cache/). A reported SNP is near a novel locus when it
lies inside the locus bounds or within 500 kb of its lead. LD with our lead: the merged genotype panel of the 8,484
Hispanic/Latino individuals (r2 >= 0.6 from ld/ld_partners_table.py output <ld partners>; other pairs from
ld/pair_ld.py output <pair ld>, plink --ld).
Outputs: results/novel_loci_prior_reports.xlsx (README, Summary per locus, Catalog hits, Khunsriraksakul 2023 hits),
         results/hits_for_ld.tsv (pairs still needing LD)
  python -I -X utf8 prior_reports.py <catalog dir> <khun dir> <locus_master.tsv> <ld partners .tsv.gz> [<pair_ld.tsv>]
(public release: the three file paths below were hard-coded relative paths in the original run; now arguments)
"""
import csv
import glob
import gzip
import json
import os
import sys
import time
import urllib.request

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

HERE = os.path.dirname(os.path.abspath(__file__))
CAT, KH = sys.argv[1], sys.argv[2]
MASTER, LD_PARTNERS = sys.argv[3], sys.argv[4]
PAIR_LD = sys.argv[5] if len(sys.argv) > 5 else ""
OUT, CACHE = os.path.join(HERE, "results"), os.path.join(HERE, "cache")
os.makedirs(OUT, exist_ok=True)
os.makedirs(CACHE, exist_ok=True)
WIN = 500_000
M = [r for r in csv.DictReader(open(MASTER, encoding="utf-8"), delimiter="\t")
     if r["known_novel"] == "novel"]


def get(url, data=None):
    for k in range(5):
        try:
            req = urllib.request.Request(url, data=json.dumps(data).encode() if data else None,
                                         headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "sle-novelty-check"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            print("  retry", e)
            time.sleep(4 * (k + 1))
    raise RuntimeError(url)


# ---- 1. catalog associations
assoc = []
for f in sorted(glob.glob(os.path.join(CAT, "a_*.json"))):
    for a in json.load(open(f, encoding="utf-8")).get("_embedded", {}).get("associations", []):
        for s in a.get("snp_allele") or []:
            if str(s.get("rs_id", "")).startswith("rs"):
                assoc.append({"rsid": s["rs_id"], "p": a.get("p_value"), "acc": a.get("accession_id"), "pmid": a.get("pubmed_id"),
                              "author": a.get("first_author"), "trait": "; ".join(a.get("reported_trait") or []),
                              "genes": ", ".join(g.get("gene_name", "") if isinstance(g, dict) else str(g) for g in (a.get("mapped_genes") or []))})
print(len(assoc), "catalog SNP-associations")
# ---- 2. Khunsriraksakul 2023
def sheet(f):
    r = list(openpyxl.load_workbook(os.path.join(KH, f), read_only=True).worksheets[0].iter_rows(values_only=True))
    return [dict(zip(r[2], x)) for x in r[3:] if x and x[0]]


SD2, SD3 = sheet("MOESM5.xlsx"), {r["rsID"]: r for r in sheet("MOESM6.xlsx")}
T1 = {"rs299629", "rs516124", "rs6662618", "rs3761847", "rs13014122", "rs12490565", "rs2288786", "rs9494331", "rs4697651",
      "rs1535271", "rs199533", "rs12529514", "rs2453044", "rs6602588", "rs6939565", "rs12992553"}  # Table 1 (16 replicable novel)
# ---- 3. GRCh37 positions of catalog rsIDs (Ensembl GRCh37), cached
posf = os.path.join(CACHE, "grch37_positions.json")
pos = json.load(open(posf)) if os.path.exists(posf) else {}
todo = sorted({a["rsid"] for a in assoc} - set(pos))
for k in range(0, len(todo), 200):
    res = get("https://grch37.rest.ensembl.org/variation/homo_sapiens", {"ids": todo[k:k + 200]})
    for rs in todo[k:k + 200]:
        m = [x for x in (res.get(rs) or {}).get("mappings", []) if x.get("assembly_name") == "GRCh37" and len(str(x.get("seq_region_name"))) <= 2]
        pos[rs] = [str(m[0]["seq_region_name"]), int(m[0]["start"])] if m else None
    json.dump(pos, open(posf, "w"))
    print(f"  positions {min(k + 200, len(todo))}/{len(todo)}")
    time.sleep(0.3)
# ---- 4. study publication dates (only studies with a hit near a novel locus)
def near(c, p, m):
    lo, hi, lp = int(m["start"]), int(m["end"]), int(m["lead_snp_pos"])
    return c == m["chr"] and (lo <= p <= hi or abs(p - lp) <= WIN)


hits = []
for a in assoc:
    q = pos.get(a["rsid"])
    if not q:
        continue
    for m in M:
        if near(q[0], q[1], m):
            hits.append({**a, "code": m["code"], "label": m["label"], "chr": q[0], "pos": q[1], "dist_kb": round((q[1] - int(m["lead_snp_pos"])) / 1000),
                         "inside": int(m["start"]) <= q[1] <= int(m["end"])})
stf = os.path.join(CACHE, "studies_v2.json")
studies = json.load(open(stf)) if os.path.exists(stf) else {}
for acc in sorted({h["acc"] for h in hits} - set(studies)):
    d = get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}")
    studies[acc] = {"initial_sample": d.get("initial_sample_size", ""), "discovery_ancestry": "; ".join(d.get("discovery_ancestry") or [])[:160]}
    json.dump(studies, open(stf, "w"))
pmf = os.path.join(CACHE, "pubmed.json")  # publication year / journal / title from Europe PMC (the v2 study record has no date)
pubs = json.load(open(pmf)) if os.path.exists(pmf) else {}
for pm in sorted({str(h["pmid"]) for h in hits} - set(pubs)):
    d = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pm}%20AND%20SRC:MED&format=json&resultType=core")
    r = (d.get("resultList", {}).get("result") or [{}])[0]
    pubs[pm] = {"date": r.get("firstPublicationDate", ""), "journal": (r.get("journalInfo") or {}).get("journal", {}).get("title", ""),
                "title": r.get("title", "")}
    json.dump(pubs, open(pmf, "w"))
for h in hits:
    h.update({k: studies.get(h["acc"], {}).get(k, "") for k in ("initial_sample", "discovery_ancestry")})
    h.update({k: pubs.get(str(h["pmid"]), {}).get(k, "") for k in ("date", "journal", "title")})
kh = []
for r in SD2:
    c, p = str(r["Chr:Pos (hg19)"]).split(":")
    for m in M:
        if near(c, int(p), m):
            s3 = SD3.get(r["rsID"])
            kh.append({"code": m["code"], "label": m["label"], "rsid": r["rsID"], "chr": c, "pos": int(p), "dist_kb": round((int(p) - int(m["lead_snp_pos"])) / 1000),
                       "inside": int(m["start"]) <= int(p) <= int(m["end"]), "gene": r["Mapped Gene"], "p": r["P value"],
                       "their_novel": ("yes (Table 1, replicable)" if r["rsID"] in T1 else ("yes" if s3 and str(s3["Novel"]) == "1" else ("no (known to them)" if s3 else "not in distance-based list")))})
# ---- 5. LD with our lead
ld = {}
for r in csv.DictReader(gzip.open(LD_PARTNERS, "rt", encoding="utf-8"), delimiter="\t"):
    if any(r["code"] == m["code"] for m in M):
        ld[(r["code"], int(r["pos"]))] = (float(r["r2"]), float(r["dprime"]))
pf = PAIR_LD
if pf and os.path.exists(pf):
    lead_of = {m["code"]: int(m["lead_snp_pos"]) for m in M}
    for r in csv.DictReader(open(pf, encoding="utf-8"), delimiter="\t"):
        code = r["label"].split("_")[0]
        if r["r2"]:
            ld.setdefault((code, int(r["pos_theirs"])), (float(r["r2"]), float(r["dprime"] or "nan")))
need = set()
for h in hits + kh:
    v = ld.get((h["code"], h["pos"]))
    h["r2_with_lead"] = v[0] if v else ""
    h["dprime"] = v[1] if v else ""
    if not v and h["pos"] != int([m for m in M if m["code"] == h["code"]][0]["lead_snp_pos"]):
        need.add((h["code"], h["chr"], [m for m in M if m["code"] == h["code"]][0]["lead_snp_pos"], h["pos"]))
    elif not v:
        h["r2_with_lead"], h["dprime"] = 1.0, 1.0
with open(os.path.join(OUT, "hits_for_ld.tsv"), "w", encoding="utf-8", newline="\n") as f:
    for code, c, a, b in sorted(need):
        f.write(f"{code}_{b}\t{c}\t{a}\t{b}\n")
print(len(need), "pairs still need LD (results/hits_for_ld.tsv)")
# ---- 6. summary per locus
def verdict(rows):
    best = max((r["r2_with_lead"] for r in rows if isinstance(r["r2_with_lead"], float)), default=None)
    return best


summ = []
for m in M:
    ch = [h for h in hits if h["code"] == m["code"]]
    kk = [h for h in kh if h["code"] == m["code"]]
    b1, b2 = verdict(ch), verdict(kk)
    first = sorted((h for h in ch if isinstance(h["r2_with_lead"], float) and h["r2_with_lead"] >= 0.5), key=lambda h: str(h["date"]))
    summ.append({"code": m["code"], "label": m["label"], "lead": m["lead_snp"],
                 "catalog SLE SNPs nearby": len({h["rsid"] for h in ch}), "catalog studies": len({h["acc"] for h in ch}),
                 "catalog best r2 with lead": b1 if b1 is not None else "", "Khunsriraksakul 2023 SNPs nearby": len(kk),
                 "Khunsriraksakul best r2 with lead": b2 if b2 is not None else "",
                 "earliest report with r2 >= 0.5": (f"{first[0]['author']} {str(first[0]['date'])[:4]} (PMID {first[0]['pmid']}; {first[0]['rsid']}, r2 {first[0]['r2_with_lead']:.2f})" if first else ""),
                 "all reports with r2 >= 0.5": "; ".join(sorted({f"{h['author']} {str(h['date'])[:4]} PMID {h['pmid']}" for h in first}))})
wb = openpyxl.Workbook()
ws = wb.active
ws.title = "README"
for i, t in enumerate([
        "Were the 12 novel SLE loci reported before? GWAS Catalog (all systemic lupus erythematosus associations, MONDO_0007915, API v2, "
        "downloaded 2026-11-06) and Khunsriraksakul et al. 2023 Nat Commun 14:668 (Table 1 and Supplementary Data 2-3).",
        "Near = inside the locus bounds or within 500 kb of our lead (GRCh37; catalog rsIDs placed with Ensembl GRCh37).",
        "r2 with lead: our merged Hispanic/Latino genotype panel (8,484 individuals); blank = not computed or SNP not in the panel.",
        "Same signal when r2 >= 0.5 (commonly used); lower r2 means a nearby but different signal (possibly secondary), still worth citing.",
        "Our novelty reference in the article: Fazel-Najafabadi et al. compilation (studies to September 2021)."], 1):
    ws.cell(i, 1, t).alignment = Alignment(wrap_text=True)
ws.column_dimensions["A"].width = 150


def add(name, rows):
    s = wb.create_sheet(name)
    if not rows:
        s.append(["none"])
        return
    h = list(rows[0])
    s.append(h)
    for c in s[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="305496")
    for r in rows:
        s.append([r.get(k, "") if not isinstance(r.get(k), bool) else ("yes" if r[k] else "no") for k in h])
    s.freeze_panes = "B2"
    for col in s.columns:
        s.column_dimensions[col[0].column_letter].width = min(60, max(9, max(len(str(c.value or "")) for c in col) + 2))


add("Summary", summ)
add("Catalog hits", sorted(hits, key=lambda h: (int(h["code"][4:]), h["pos"])))
add("Khunsriraksakul 2023", sorted(kh, key=lambda h: (int(h["code"][4:]), h["pos"])))
wb.save(os.path.join(OUT, "novel_loci_prior_reports.xlsx"))
for s in summ:
    print(s["label"], "| catalog SNPs", s["catalog SLE SNPs nearby"], "best r2", s["catalog best r2 with lead"], "| Khun", s["Khunsriraksakul 2023 SNPs nearby"],
          s["Khunsriraksakul best r2 with lead"], "|", s["earliest report with r2 >= 0.5"])
