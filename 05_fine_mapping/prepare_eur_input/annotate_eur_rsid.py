#!/usr/bin/env python
"""Add an rsID column to SuSiEx's European input (susiexSNAKmake gwas/eur.tsv), 2026-10-06.

Why: eur.tsv identifies SNPs only as chr:pos:nea:ea (varid); scripts/extract_locus_sumstats.py used that as SuSiEx's SNP
ID, while the 1000 Genomes EUR LD panel uses rsIDs, so no EUR SNP matched and SuSiEx dropped EUR from every "joint"
fine-mapping (all 90 credible sets: empty EUR columns, posterior 0.5).

Source of rsIDs: dbSNP build 151, GRCh37.p13, one VCF per chromosome (<chrom>.vcf.gz, X.vcf.gz for chromosome 23),
the same files LYNXgwas uses as its "dbsnp_hg19" database.
Matching rule as LYNXgwas's RsidMatcher: same chromosome and position, and the SNP's allele pair equals {REF, one ALT}
of the dbSNP record -- on the forward strand, or on the reverse strand for non-palindromic pairs. Several matching
records at one position: the lowest rs number. Unmatched SNPs keep an empty rsid. All other columns are unchanged.
Chromosomes are processed in parallel. --apply writes eur.tsv (previous file archived as
<eur dir>/pre_2026-10-06_rsid/eur.tsv); without it, writes out/eur_rsid_preview.tsv.gz and the match summary.
  python annotate_eur_rsid.py <eur.tsv> <dbSNP 151 GRCh37 VCF dir> [--apply]
(public release: the two paths were hard-coded in the original run; now arguments)"""
import gzip
import os
import shutil
import sys
from collections import defaultdict
from multiprocessing import Pool

import pandas as pd

_args = [a for a in sys.argv[1:] if a != "--apply"]
EUR, DB = _args[0], _args[1]
GW = os.path.dirname(os.path.abspath(EUR))
HERE = os.path.dirname(os.path.abspath(__file__))
TMP = os.path.join(HERE, "out", "rsid_tmp")
COMP = str.maketrans("ACGT", "TGCA")
DBNAME = {"23": "X"}   # eur.tsv codes chromosome X as 23; dbSNP files are named X.vcf.gz


def work(chrom):
    snps = pd.read_pickle(os.path.join(TMP, f"{chrom}.pkl"))   # columns: idx, pos, a1, a2 (upper case)
    want = defaultdict(list)
    for i, p, a, b in zip(snps.idx.values, snps.pos.values, snps.a1.values, snps.a2.values):
        want[int(p)].append((i, a, b))
    best = {}   # idx -> (rsnum, how)
    n_lines = 0
    with gzip.open(os.path.join(DB, f"{DBNAME.get(chrom, chrom)}.vcf.gz"), "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            n_lines += 1
            f = line.split("\t", 5)
            p = int(f[1])
            if p not in want:
                continue
            rid = f[2]
            if not rid.startswith("rs"):
                continue
            ref, alts = f[3].upper(), f[4].upper().split(",")
            for i, a, b in want[p]:
                pair = {a, b}
                fwd = any(pair == {ref, x} for x in alts)
                how = "forward"
                if not fwd:
                    if {a, b} in ({"A", "T"}, {"C", "G"}):
                        continue
                    rc = {a.translate(COMP)[::-1], b.translate(COMP)[::-1]}
                    if not any(rc == {ref, x} for x in alts):
                        continue
                    how = "reverse"
                num = int(rid[2:])
                if i not in best or (best[i][1] == "reverse" and how == "forward") or \
                        (best[i][1] == how and num < best[i][0]):
                    best[i] = (num, how)
    return chrom, n_lines, {i: ("rs%d" % v[0], v[1]) for i, v in best.items()}


if __name__ == "__main__":
    os.makedirs(TMP, exist_ok=True)
    df = pd.read_csv(EUR, sep="\t", dtype=str, keep_default_na=False)
    print(f"eur.tsv rows: {len(df):,}; columns: {list(df.columns)}")
    if "rsid" in df.columns:
        sys.exit("eur.tsv already has an rsid column")
    chroms = sorted(df.chrom.unique(), key=lambda c: int(c) if c.isdigit() else 99)
    for c in chroms:
        s = df[df.chrom == c]
        pd.DataFrame({"idx": s.index.values, "pos": pd.to_numeric(s.pos).astype("int64").values,
                      "a1": s.ea.str.upper().values, "a2": s.nea.str.upper().values}).to_pickle(os.path.join(TMP, f"{c}.pkl"))
    db_chroms = [c for c in chroms if os.path.exists(os.path.join(DB, f"{DBNAME.get(c, c)}.vcf.gz"))]
    print("chromosomes:", chroms, "| without a dbSNP file:", sorted(set(chroms) - set(db_chroms)))
    rs = [""] * len(df)
    how = [""] * len(df)
    with Pool(min(len(db_chroms), 24)) as pool:
        for chrom, n_lines, res in pool.imap_unordered(work, sorted(db_chroms, key=lambda c: -os.path.getsize(os.path.join(DB, f"{DBNAME.get(c, c)}.vcf.gz")))):
            for i, (r, h) in res.items():
                rs[i], how[i] = r, h
            print(f"  chr{chrom}: {n_lines:,} dbSNP records; matched {len(res):,} of {int((df.chrom == chrom).sum()):,}", flush=True)
    df["rsid"] = rs
    h = pd.Series(how)
    pal = df.ea.str.upper().str.cat(df.nea.str.upper()).isin(["AT", "TA", "CG", "GC"])
    print(f"matched: {int((h != '').sum()):,} of {len(df):,} ({100 * (h != '').mean():.2f}%); forward {int((h == 'forward').sum()):,}, "
          f"reverse strand {int((h == 'reverse').sum()):,}; palindromic matched {int(((h != '') & pal).sum()):,} of {int(pal.sum()):,}")
    # one rsID, one row: at multi-allelic positions one dbSNP record can match several rows (different allele
    # pairs); the rsID goes to the row with the most contributing cohorts, then the smallest SE; the others keep only
    # their varid (otherwise the extractor's drop_duplicates(SNP) would keep an arbitrary one of them)
    dup = df[df.rsid != ""].rsid.duplicated(keep=False)
    print(f"rsIDs matched to more than one row: {int(dup.sum()):,} rows")
    d = df[(df.rsid != "") & df.rsid.duplicated(keep=False)].copy()
    d["_n"] = d.direction.str.count("[+-]")
    d["_se"] = pd.to_numeric(d.se)
    keep = d.sort_values(["rsid", "_n", "_se"], ascending=[True, False, True]).drop_duplicates("rsid").index
    lose = d.index.difference(keep)
    df.loc[lose, "rsid"] = ""
    for i in lose:
        how[i] = ""
    has = df.rsid != ""
    print(f"  kept on {len(keep):,} rows, removed from {len(lose):,}; rows with an rsID now {int(has.sum()):,} "
          f"({100 * has.mean():.2f}%); duplicates left: {int(df[has].rsid.duplicated().sum())}")
    if "--apply" in sys.argv:
        arch = os.path.join(GW, "pre_2026-10-06_rsid")
        os.makedirs(arch, exist_ok=True)
        if not os.path.exists(os.path.join(arch, "eur.tsv")):
            shutil.copy2(EUR, os.path.join(arch, "eur.tsv"))
        df.to_csv(EUR, sep="\t", index=False)
        print("wrote", EUR)
    else:
        df.assign(rsid_how=how).to_csv(os.path.join(HERE, "out", "eur_rsid_preview.tsv.gz"), sep="\t", index=False)
        print("preview written: out/eur_rsid_preview.tsv.gz")
