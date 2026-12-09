#!/usr/bin/env python3
"""Build a fizi-compatible sumstats.gz directly from prep_fizi_input.py's
output, bypassing `fizi munge`.

Why this exists (2026-08-29): fizi munge computes a sanity check that the
median of the signed sumstat column is close to 0, which is a reasonable
check for genome-wide summary stats (many independent loci) but a poor fit
for a single small imputation window (~1-2Mb) where all SNPs are in tight
local LD and a non-zero median beta is expected, not a labeling bug. When
that check fails, fizi's munge silently swallows the resulting exception
(broad try/except), never writes sumstats.gz, but still logs "Conversion
finished" and exits 0 -- so the failure is only visible as a downstream
"file not found" in `fizi impute`. Confirmed empirically (2026-08-29) that
fizi's own Z/SE columns are simply Z=BETA/SE and SE=SE (unchanged), by
cross-checking a successful run's sumstats.gz against its prep.tsv.

Output format (verified to match `fizi munge`'s actual output exactly):
    CHR  SNP  BP  A1  A2  Z  SE  N
"""
import argparse
import csv
import gzip


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--prep-tsv", required=True, help="Output of prep_fizi_input.py")
    p.add_argument("--output", required=True, help="Output sumstats.gz path")
    return p.parse_args()


def main():
    args = parse_args()
    with open(args.prep_tsv, "r", newline="") as in_fh, gzip.open(args.output, "wt") as out_fh:
        reader = csv.DictReader(in_fh, delimiter="\t")
        out_fh.write("CHR\tSNP\tBP\tA1\tA2\tZ\tSE\tN\n")
        n_written = 0
        n_skipped = 0
        for row in reader:
            try:
                beta = float(row["BETA"])
                se = float(row["SE"])
            except (KeyError, ValueError):
                n_skipped += 1
                continue
            if se == 0:
                n_skipped += 1
                continue
            z = beta / se
            out_fh.write("{chr}\t{snp}\t{bp}\t{a1}\t{a2}\t{z:.6g}\t{se:.6g}\t{n}\n".format(
                chr=row["CHR"], snp=row["SNP"], bp=row["BP"],
                a1=row["A1"], a2=row["A2"], z=z, se=se, n=row["N"],
            ))
            n_written += 1
    print("Wrote {w} rows ({s} skipped: missing/zero SE) to {o}".format(
        w=n_written, s=n_skipped, o=args.output))


if __name__ == "__main__":
    main()
