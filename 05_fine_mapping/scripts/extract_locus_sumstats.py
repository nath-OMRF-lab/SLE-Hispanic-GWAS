#!/usr/bin/env python3
"""Extract one locus window from a raw population GWAS file and write it out
standardized to the column layout SuSiEx's --*_col flags will point at:
    SNP  CHR  BP  A1  A2  P  BETA  SE
(A1 = effect allele, matching BETA's direction; A2 = other allele.)

Each of the three raw files this project uses has a different layout and a
different notion of "SNP identifier" (hisp/eas have real rsIDs available;
eur does not, so its SNP column falls back to the file's own chr:pos:allele
varid) -- handled explicitly per --population rather than by a generic
column-guessing heuristic, since there are only three fixed, known formats.
"""
import argparse
import os

import pandas as pd


def _mkdir_for(path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)


def _load_hisp(path, chrom, start, end):
    usecols = ["Chromosome", "Position", "MarkerName", "Allele1", "Allele2", "Effect", "StdErr", "P-value"]
    df = pd.read_csv(path, sep="\t", usecols=usecols, dtype={"Chromosome": str})
    df["Chromosome"] = df["Chromosome"].str.replace("chr", "", regex=False).str.strip()
    df = df[(df["Chromosome"] == str(chrom)) & (df["Position"] >= start) & (df["Position"] <= end)]
    out = pd.DataFrame({
        "SNP": df["MarkerName"],
        "CHR": df["Chromosome"],
        "BP": df["Position"].astype("int64"),
        "A1": df["Allele1"].astype(str).str.upper(),
        "A2": df["Allele2"].astype(str).str.upper(),
        "P": pd.to_numeric(df["P-value"], errors="coerce"),
        "BETA": pd.to_numeric(df["Effect"], errors="coerce"),
        "SE": pd.to_numeric(df["StdErr"], errors="coerce"),
    })
    return out


def _load_eur(path, chrom, start, end):
    # 2026-10-06: eur.tsv now carries an rsid column (dbSNP 151 / GRCh37, matched by chr:pos + alleles; added by
    # prepare_eur_input/annotate_eur_rsid.py). SuSiEx joins sumstats to the LD panel
    # by SNP ID, so with the varid alone no EUR SNP matched the rsID-based 1000 Genomes panel and SuSiEx silently
    # dropped EUR from every joint fine-mapping. Rows without a dbSNP match keep the varid.
    usecols = ["chrom", "pos", "ea", "nea", "beta", "se", "p", "varid", "rsid"]
    df = pd.read_csv(path, sep="\t", usecols=usecols, dtype={"chrom": str, "rsid": str})
    df["chrom"] = df["chrom"].str.replace("chr", "", regex=False).str.strip()
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df = df[(df["chrom"] == str(chrom)) & (df["pos"] >= start) & (df["pos"] <= end)]
    out = pd.DataFrame({
        "SNP": df["rsid"].where(df["rsid"].fillna("").str.startswith("rs"), df["varid"]),
        "CHR": df["chrom"],
        "BP": df["pos"].astype("int64"),
        "A1": df["ea"].astype(str).str.upper(),
        "A2": df["nea"].astype(str).str.upper(),
        "P": pd.to_numeric(df["p"], errors="coerce"),
        "BETA": pd.to_numeric(df["beta"], errors="coerce"),
        "SE": pd.to_numeric(df["se"], errors="coerce"),
    })
    return out


def _load_eas(path, chrom, start, end):
    usecols = ["snpid", "chrom", "pos", "ea", "nea", "beta", "se", "p"]
    df = pd.read_csv(path, sep="\t", usecols=usecols, dtype={"chrom": str})
    df["chrom"] = df["chrom"].str.replace("chr", "", regex=False).str.strip()
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df = df[(df["chrom"] == str(chrom)) & (df["pos"] >= start) & (df["pos"] <= end)]
    out = pd.DataFrame({
        "SNP": df["snpid"],  # real rsID column, preferred over markername/varid
        "CHR": df["chrom"],
        "BP": df["pos"].astype("int64"),
        "A1": df["ea"].astype(str).str.upper(),
        "A2": df["nea"].astype(str).str.upper(),
        "P": pd.to_numeric(df["p"], errors="coerce"),
        "BETA": pd.to_numeric(df["beta"], errors="coerce"),
        "SE": pd.to_numeric(df["se"], errors="coerce"),
    })
    return out


_LOADERS = {"hisp": _load_hisp, "eur": _load_eur, "eas": _load_eas}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--population", required=True, choices=sorted(_LOADERS.keys()))
    ap.add_argument("--gwas", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--done-file", required=True)
    args = ap.parse_args()

    _mkdir_for(args.out_tsv)
    _mkdir_for(args.done_file)

    out = _LOADERS[args.population](args.gwas, args.chrom, args.start, args.end)
    out = out.dropna(subset=["SNP", "CHR", "BP", "A1", "A2", "P", "BETA", "SE"])
    out = out.sort_values("BP").drop_duplicates(subset=["SNP"], keep="first")

    out.to_csv(args.out_tsv, sep="\t", index=False)
    with open(args.done_file, "w", encoding="utf-8") as fh:
        fh.write("ok\n")

    print(f"[extract_locus_sumstats] {args.population} chr{args.chrom}:{args.start}-{args.end}: "
          f"{len(out)} SNPs -> {args.out_tsv}")


if __name__ == "__main__":
    main()
