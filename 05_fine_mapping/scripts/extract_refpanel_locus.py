#!/usr/bin/env python3
"""Slice a population's 1000G plink reference panel down to one locus window
(plink2 --chr/--from-bp/--to-bp --make-bed), for SuSiEx's --ref_file input.
"""
import argparse
import json
import os
import subprocess


def _mkdir_for(path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)


def _count_lines(path):
    if not os.path.exists(path):
        return 0
    with open(path, "r", encoding="utf-8") as fh:
        return sum(1 for _ in fh)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ref-prefix", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--diag-json", required=True)
    ap.add_argument("--done-file", required=True)
    args = ap.parse_args()

    _mkdir_for(args.out_prefix + ".bed")
    _mkdir_for(args.diag_json)
    _mkdir_for(args.done_file)

    make_bed_cmd = [
        "plink2", "--bfile", args.ref_prefix,
        "--chr", str(args.chrom),
        "--from-bp", str(args.start),
        "--to-bp", str(args.end),
        "--make-bed",
        "--out", args.out_prefix,
    ]
    subprocess.run(make_bed_cmd, check=True)

    freq_cmd = ["plink2", "--bfile", args.out_prefix, "--freq", "--out", args.out_prefix]
    subprocess.run(freq_cmd, check=True)

    n_variants = _count_lines(args.out_prefix + ".bim")
    diag = {
        "requested_window": {"chr": args.chrom, "start": args.start, "end": args.end},
        "ref_prefix_in": args.ref_prefix,
        "ref_prefix_out": args.out_prefix,
        "n_variants_extracted": n_variants,
    }
    with open(args.diag_json, "w", encoding="utf-8") as fh:
        json.dump(diag, fh, indent=2)
    with open(args.done_file, "w", encoding="utf-8") as fh:
        fh.write("ok\n")

    print(f"[extract_refpanel_locus] {args.ref_prefix} chr{args.chrom}:{args.start}-{args.end}: "
          f"{n_variants} variants -> {args.out_prefix}.bed")


if __name__ == "__main__":
    main()
