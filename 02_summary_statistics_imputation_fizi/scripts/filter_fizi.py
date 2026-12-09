#!/usr/bin/env python3
"""Filter fizi-imputed sumstats and enrich with refpanel allele frequencies.

Two-phase tool used by rules/05_filter_fizi.smk:

  --phase prefilter
      Read fizi *.imputed.sumstat, drop rows by TYPE / R2.BLUP / |Z| /
      palindromic alleles. Write a pre-filtered TSV (no MAF yet) and a
      plink-compatible SNP list to use with `plink --extract`.

  --phase merge
      Read the pre-filtered TSV plus a plink `.frq` file, align the A1/MAF
      from plink to the fizi A_EFFECT/A_ALT columns (so EAF == frequency of
      the EFFECT allele, AAF == frequency of the alternative allele), apply
      the MAF filter, and write the final filtered.tsv.gz plus a summary.

Why two phases? plink can compute frequencies for hundreds of thousands of
SNPs in seconds, but only on a SNP subset extracted with --extract. Doing
the QC filters first keeps the plink call small and the merge unambiguous.

Allele frequency conventions (verified):
  - plink 1.9 `--freq --keep-allele-order` reports MAF and A1/A2 from the
    .bim file as-is (no minor-allele rewrite). MAF here is the frequency of
    the bim A1 allele (which is what the .bim's column 5 says).
  - We align by (CHR, BP, {A_EFFECT, A_ALT}) -> {bim A1, bim A2}:
      * if A_EFFECT == bim A1: EAF = MAF,           AAF = 1 - MAF
      * if A_EFFECT == bim A2: EAF = 1 - MAF,       AAF = MAF
      * else (mismatch / strand flip after dropping palindromic): drop SNP.
  - MAF column in output is min(EAF, AAF) (true minor allele frequency).
"""
import argparse
import gzip
import sys

PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--phase", required=True, choices=["prefilter", "merge"])
    # prefilter inputs / outputs
    p.add_argument("--imputed", help="fizi .imputed.sumstat (prefilter input)")
    p.add_argument("--prefiltered", help="output/input pre-filtered TSV")
    p.add_argument("--snplist", help="output SNP list for plink --extract (prefilter)")
    # filter thresholds
    p.add_argument("--r2-min", type=float, default=0.6)
    p.add_argument("--z-abs-max", type=float, default=37.0)
    p.add_argument("--keep-observed", action="store_true")
    p.add_argument("--drop-palindromic", action="store_true")
    # merge inputs / outputs
    p.add_argument("--frq", help="plink .frq from --freq --keep-allele-order")
    p.add_argument("--output", help="final filtered.tsv.gz (merge phase)")
    p.add_argument("--summary", help="final summary.tsv (merge phase)")
    p.add_argument("--maf-min", type=float, default=0.01)
    return p.parse_args()


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def phase_prefilter(a):
    needed = ("imputed", "prefiltered", "snplist")
    for k in needed:
        if not getattr(a, k):
            sys.exit("ERROR: --{} required for prefilter phase".format(k.replace("_", "-")))

    counts = dict(total=0, kept=0, drop_type=0, drop_r2=0, drop_z=0,
                  drop_palindromic=0, drop_missing=0)

    with opener(a.imputed) as fin, \
            open(a.prefiltered, "w") as fout, \
            open(a.snplist, "w") as flist:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        for col in ("CHR", "SNP", "BP", "A_EFFECT", "A_ALT", "TYPE",
                    "Z", "R2.BLUP"):
            if col not in idx:
                sys.exit("ERROR: missing column '{}' in {}".format(col, a.imputed))
        fout.write("\t".join(header) + "\n")

        for line in fin:
            counts["total"] += 1
            row = line.rstrip("\n").split("\t")
            try:
                t = row[idx["TYPE"]]
                z = row[idx["Z"]]
                r2 = row[idx["R2.BLUP"]]
                a1 = row[idx["A_EFFECT"]].upper()
                a2 = row[idx["A_ALT"]].upper()
                snp = row[idx["SNP"]]
            except IndexError:
                counts["drop_missing"] += 1
                continue

            if t == "gwas":
                if not a.keep_observed:
                    counts["drop_type"] += 1
                    continue
            elif t != "imputed":
                counts["drop_type"] += 1
                continue

            try:
                z_val = float(z)
            except ValueError:
                counts["drop_missing"] += 1
                continue
            if abs(z_val) > a.z_abs_max:
                counts["drop_z"] += 1
                continue

            if t == "imputed":
                try:
                    r2_val = float(r2)
                except ValueError:
                    counts["drop_missing"] += 1
                    continue
                if r2_val < a.r2_min:
                    counts["drop_r2"] += 1
                    continue

            if a.drop_palindromic and (a1, a2) in PALINDROMIC:
                counts["drop_palindromic"] += 1
                continue

            fout.write(line)
            flist.write(snp + "\n")
            counts["kept"] += 1

    sys.stderr.write("[prefilter] {}\n".format(counts))


def phase_merge(a):
    needed = ("prefiltered", "frq", "output", "summary")
    for k in needed:
        if not getattr(a, k):
            sys.exit("ERROR: --{} required for merge phase".format(k.replace("_", "-")))

    # Load plink .frq: CHR SNP A1 A2 MAF NCHROBS (whitespace-delimited)
    freq = {}
    with open(a.frq) as fh:
        header = fh.readline().split()
        try:
            i_snp = header.index("SNP")
            i_a1 = header.index("A1")
            i_a2 = header.index("A2")
            i_maf = header.index("MAF")
            i_n = header.index("NCHROBS")
        except ValueError:
            sys.exit("ERROR: unexpected .frq header in {}: {}".format(a.frq, header))
        for line in fh:
            parts = line.split()
            if len(parts) <= max(i_snp, i_a1, i_a2, i_maf, i_n):
                continue
            try:
                freq[parts[i_snp]] = (
                    parts[i_a1].upper(),
                    parts[i_a2].upper(),
                    float(parts[i_maf]),
                    parts[i_n],
                )
            except ValueError:
                continue

    counts = dict(total=0, kept=0, drop_no_freq=0, drop_allele_mismatch=0,
                  drop_maf=0)

    out_open = gzip.open if a.output.endswith(".gz") else open
    with opener(a.prefiltered) as fin, out_open(a.output, "wt") as fout:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        out_header = header + ["EAF", "AAF", "MAF", "NCHROBS"]
        fout.write("\t".join(out_header) + "\n")
        for line in fin:
            counts["total"] += 1
            row = line.rstrip("\n").split("\t")
            snp = row[idx["SNP"]]
            ae = row[idx["A_EFFECT"]].upper()
            aa = row[idx["A_ALT"]].upper()

            ent = freq.get(snp)
            if ent is None:
                counts["drop_no_freq"] += 1
                continue
            bim_a1, bim_a2, bim_maf, nchr = ent

            # Align allele frequency to fizi's A_EFFECT/A_ALT.
            if ae == bim_a1 and aa == bim_a2:
                eaf = bim_maf            # plink MAF is freq(A1) here
                aaf = 1.0 - bim_maf
            elif ae == bim_a2 and aa == bim_a1:
                eaf = 1.0 - bim_maf
                aaf = bim_maf
            else:
                counts["drop_allele_mismatch"] += 1
                continue

            true_maf = min(eaf, aaf)
            if true_maf < a.maf_min:
                counts["drop_maf"] += 1
                continue

            row.extend([
                "{:.6g}".format(eaf),
                "{:.6g}".format(aaf),
                "{:.6g}".format(true_maf),
                nchr,
            ])
            fout.write("\t".join(row) + "\n")
            counts["kept"] += 1

    with open(a.summary, "w") as sf:
        sf.write("metric\tvalue\n")
        sf.write("prefiltered_input\t{}\n".format(a.prefiltered))
        sf.write("frq\t{}\n".format(a.frq))
        sf.write("maf_min\t{}\n".format(a.maf_min))
        for k in ("total", "kept", "drop_no_freq", "drop_allele_mismatch", "drop_maf"):
            sf.write("{}\t{}\n".format(k, counts[k]))


def main():
    a = parse_args()
    if a.phase == "prefilter":
        phase_prefilter(a)
    else:
        phase_merge(a)


if __name__ == "__main__":
    main()
