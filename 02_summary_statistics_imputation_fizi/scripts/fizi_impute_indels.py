#!/usr/bin/env python3
"""Run fizi's imputation algorithm with indel reference variants allowed.

Why this exists (2026-08-31): the installed `fizi impute` CLI
(/usr/local/analysis/fizi/0.7.1/bin/fizi) calls
`pyfizi.RefPanel.subset_by_pos(chrom, start, stop)` with no override for
every imputation window, which defaults to `clean_snps=True`. That runs
every reference variant through `pyfizi.check_valid_snp()`, a lookup table
of two-letter A/T/C/G pairs only -- so any indel (e.g. a T/TG indel) is
silently dropped from the reference panel before imputation ever sees it,
regardless of how the reference panel itself is built. There is no CLI flag
to disable this, and the installed module/CLI are not user-writable, so
this is a separate driver that reimplements the CLI's `impute()` loop
(faithfully, from bin/fizi) and monkeypatches `pyfizi.check_valid_snp` to
keep indel rows (still applying the original strand-ambiguity filter to
true SNPs). This does not touch the installed pyfizi package -- the patch
is local to this process.

Usage mirrors `fizi impute`:
    python scripts/fizi_impute_indels.py SUMSTATS.gz REFPANEL_PREFIX \\
        --chr 16 --start 45900000 --stop 48000000 \\
        --window-size 250kb --buffer-size 250kb \\
        --min-prop 0.1 --ridge-term 0.1 -o OUTPREFIX
"""
import argparse
import logging
import re
import sys

import pandas as pd
import pyfizi


def parse_pos(pos, option):
    match = re.match(r"^(([0-9]*[.])?[0-9]+)(mb|kb)?$", pos, flags=re.IGNORECASE)
    if not match:
        raise ValueError("Option {} {} is an invalid genomic position".format(option, pos))
    value = float(match.group(1))
    mod = match.group(3)
    if mod:
        mod = mod.upper()
        if mod == "MB":
            value *= 1000000
        elif mod == "KB":
            value *= 1000
    return value


def _patch_check_valid_snp():
    """Allow indel (multi-character allele) reference rows through
    RefPanel.subset_by_pos's clean_snps filter, while still applying the
    original strand-ambiguity check to true (single-character-allele) SNPs.
    """
    original = pyfizi.check_valid_snp

    def patched(a1, a2):
        is_snp = (a1.str.len() == 1) & (a2.str.len() == 1)
        valid = pd.Series(True, index=a1.index)
        if is_snp.any():
            valid.loc[is_snp] = original(a1[is_snp], a2[is_snp])
        return valid

    pyfizi.check_valid_snp = patched


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gwas", help="GWAS summary data (fizi-munged sumstats.gz)")
    p.add_argument("ref", help="Path to reference panel PLINK data (bed/bim/fam prefix)")
    p.add_argument("--chr", default=None)
    p.add_argument("--start", default=None)
    p.add_argument("--stop", default=None)
    p.add_argument("--window-size", default="250kb")
    p.add_argument("--buffer-size", default="250kb")
    p.add_argument("--min-prop", default=0.5, type=float)
    p.add_argument("--ridge-term", default=0.1, type=float)
    p.add_argument("-o", "--output", default="FIZI")
    p.add_argument("-v", "--verbose", default=False, action="store_true")
    return p.parse_args()


def main():
    args = parse_args()

    logging.basicConfig(
        stream=sys.stdout,
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="[%(asctime)s - %(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    log = logging.getLogger(pyfizi.LOG)

    _patch_check_valid_snp()

    chrom = None
    start_bp = None
    stop_bp = None
    if any(x is not None for x in [args.chr, args.start, args.stop]):
        if args.start is not None and args.chr is None:
            raise ValueError("Option --start cannot be set unless --chr is specified")
        if args.stop is not None and args.chr is None:
            raise ValueError("Option --stop cannot be set unless --chr is specified")
        chrom = args.chr
        start_bp = parse_pos(args.start, "--start") if args.start is not None else None
        stop_bp = parse_pos(args.stop, "--stop") if args.stop is not None else None
        if start_bp is not None and stop_bp is not None and start_bp >= stop_bp:
            raise ValueError("Specified --start position must be before --stop position")

    window_size = parse_pos(args.window_size, "--window-size")
    buffer_size = parse_pos(args.buffer_size, "--buffer-size")

    min_prop = args.min_prop
    if min_prop <= 0 or min_prop >= 1:
        raise ValueError("--min-prop must be strictly bounded in (0, 1)")

    log.info("Preparing GWAS summary file")
    gwas = pyfizi.GWAS.parse_gwas(args.gwas)
    if chrom is not None:
        gwas = gwas.subset_by_pos(chrom, start_bp, stop_bp)

    log.info("Preparing reference SNP data (indels allowed)")
    ref = pyfizi.RefPanel.parse_plink(args.ref)

    log.info("Starting summary statistics imputation with window size {} and buffer size {}".format(
        window_size, buffer_size))
    written = False
    with open("{}.sumstat".format(args.output), "w") as output:
        partitions = ref.get_partitions(window_size, chrom, start_bp, stop_bp)
        for part_chrom, start, stop in partitions:
            pstart = max(1, start - buffer_size)
            pstop = stop + buffer_size

            part_gwas = gwas.subset_by_pos(part_chrom, pstart, pstop)
            if len(part_gwas) == 0:
                log.warning("No GWAS SNPs found at {}:{} - {}:{}. Skipping".format(
                    part_chrom, int(pstart), part_chrom, int(pstop)))
                continue

            part_ref = ref.subset_by_pos(part_chrom, pstart, pstop)
            if len(part_ref) == 0:
                log.warning("No reference SNPs found at {}:{} - {}:{}. Skipping".format(
                    part_chrom, int(pstart), part_chrom, int(pstop)))
                imputed_gwas = pyfizi.create_output(part_gwas, start=start, stop=stop)
                pyfizi.write_output(imputed_gwas, output, append=written)
                written = True
                continue

            imputed_gwas = pyfizi.impute_gwas(
                part_gwas, part_ref, prop=min_prop, start=start, stop=stop, ridge=args.ridge_term,
            )
            pyfizi.write_output(imputed_gwas, output, append=written)
            written = True

    log.info("Finished summary statistic imputation")


if __name__ == "__main__":
    main()
