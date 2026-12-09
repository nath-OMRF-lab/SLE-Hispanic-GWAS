#!/usr/bin/env python3
"""Prepare a fizi-compatible summary statistics TSV from a harmonized GWAS file.

Joins the harmonized GWAS (chrom/pos/ea/nea/beta/se/p) with the reference
PLINK BIM on (chrom, pos) so that the SNP id used downstream matches the
reference panel rsid (fizi matches sumstats and reference by SNP id).
"""
import argparse
import csv
import os
import sys


def normalize_chrom(value):
    v = str(value).strip()
    if v.lower().startswith("chr"):
        v = v[3:]
    return v


def normalize_allele(value):
    return str(value).strip().upper()


def find_column(fieldnames, candidates):
    lower_map = {name.lower(): name for name in fieldnames}
    for cand in candidates:
        if cand in lower_map:
            return lower_map[cand]
    return None


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--gwas", required=True, help="Harmonized GWAS TSV")
    p.add_argument("--bim", required=True, help="Reference panel PLINK .bim")
    p.add_argument("--output", required=True, help="Output sumstats TSV (with N)")
    p.add_argument("--done", required=True, help="Done marker path")
    p.add_argument("--n", required=True, type=int, help="GWAS sample size")
    p.add_argument("--chrom", required=True, help="Target chromosome (filter)")
    return p.parse_args()


def load_bim_index(path, chrom_target):
    idx = {}
    with open(path, "r") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 6:
                continue
            chrom, snp, _cm, pos_raw, a1, a2 = parts[:6]
            if normalize_chrom(chrom) != chrom_target:
                continue
            try:
                pos = int(float(pos_raw))
            except ValueError:
                continue
            idx[pos] = (snp, normalize_allele(a1), normalize_allele(a2))
    return idx


def main():
    args = parse_args()
    chrom_target = normalize_chrom(args.chrom)

    out_dir = os.path.dirname(args.output)
    done_dir = os.path.dirname(args.done)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if done_dir:
        os.makedirs(done_dir, exist_ok=True)

    bim_idx = load_bim_index(args.bim, chrom_target)

    written = 0
    skipped_no_match = 0
    skipped_bad = 0
    total = 0

    with open(args.gwas, "r", newline="") as in_fh:
        reader = csv.DictReader(in_fh, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError("Harmonized GWAS has no header")

        chrom_col = find_column(reader.fieldnames, ["chrom", "chr", "chromosome"])
        pos_col = find_column(reader.fieldnames, ["pos", "position", "bp", "base_pair_location"])
        # "alt"/"ref" added 2026-08-29: harmonize_to_ref.py already recognizes and
        # correctly harmonizes these column names (its own ea/nea candidate lists
        # include "alt"/"ref"), but leaves the original column headers in place --
        # this list must match, or GWAS files using raw VCF-style REF/ALT headers
        # (e.g. Fin, a REGENIE-style export) fail here even though harmonization
        # succeeded. REGENIE/VCF convention: BETA is per ALT allele, so ALT=ea, REF=nea.
        ea_col = find_column(reader.fieldnames, ["ea", "effect_allele", "effectallele", "a1", "alt"])
        nea_col = find_column(
            reader.fieldnames,
            ["nea", "non_effect_allele", "other_allele", "otherallele", "a2", "ref"],
        )
        beta_col = find_column(reader.fieldnames, ["beta", "effect"])
        se_col = find_column(reader.fieldnames, ["se", "standard_error", "stderr"])
        p_col = find_column(reader.fieldnames, ["p", "pval", "pvalue", "p_value"])

        missing = [n for n, v in [
            ("chrom", chrom_col), ("pos", pos_col), ("ea", ea_col),
            ("nea", nea_col), ("beta", beta_col), ("se", se_col), ("p", p_col),
        ] if v is None]
        if missing:
            raise RuntimeError("Harmonized GWAS missing required columns: " + ",".join(missing))

        with open(args.output, "w") as out_fh:
            out_fh.write("SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tN\n")
            for row in reader:
                total += 1
                if normalize_chrom(row[chrom_col]) != chrom_target:
                    continue
                try:
                    pos = int(float(row[pos_col]))
                except (TypeError, ValueError):
                    skipped_bad += 1
                    continue
                hit = bim_idx.get(pos)
                if hit is None:
                    skipped_no_match += 1
                    continue
                snp, _ba1, _ba2 = hit
                ea = normalize_allele(row[ea_col])
                nea = normalize_allele(row[nea_col])
                beta = row[beta_col].strip()
                se = row[se_col].strip()
                pval = row[p_col].strip()
                if not beta or not se or not pval:
                    skipped_bad += 1
                    continue
                out_fh.write("{snp}\t{chr}\t{bp}\t{a1}\t{a2}\t{b}\t{s}\t{p}\t{n}\n".format(
                    snp=snp, chr=chrom_target, bp=pos, a1=ea, a2=nea,
                    b=beta, s=se, p=pval, n=args.n,
                ))
                written += 1

    with open(args.done, "w") as done_fh:
        done_fh.write(
            "status=ok\nchrom={c}\ntotal={t}\nwritten={w}\nno_ref_match={nm}\nbad_rows={br}\nN={n}\n".format(
                c=args.chrom, t=total, w=written, nm=skipped_no_match, br=skipped_bad, n=args.n,
            )
        )

    print(
        "Prepared fizi input: {w}/{t} rows written ({nm} no ref match, {br} bad)".format(
            w=written, t=total, nm=skipped_no_match, br=skipped_bad,
        ),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
