#!/usr/bin/env python3
import argparse
import csv
import os
import sys


def normalize_chrom(value: str) -> str:
    v = str(value).strip()
    if v.lower().startswith("chr"):
        v = v[3:]
    return v


def find_column(fieldnames, candidates):
    lower_map = {name.lower(): name for name in fieldnames}
    for candidate in candidates:
        if candidate in lower_map:
            return lower_map[candidate]
    return None


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract GWAS rows for a chromosome region"
    )
    parser.add_argument("--input", required=True, help="Input GWAS TSV")
    parser.add_argument("--output", required=True, help="Output filtered TSV")
    parser.add_argument("--done", required=True, help="Done marker path")
    parser.add_argument("--chrom", required=True, help="Chromosome value")
    parser.add_argument("--start", type=int, default=None, help="Start position (inclusive)")
    parser.add_argument("--end", type=int, default=None, help="End position (inclusive)")
    return parser.parse_args()


def matches_region(row, chrom_col, pos_col, chrom_target, start, end):
    row_chr = normalize_chrom(row.get(chrom_col, ""))
    if row_chr != chrom_target:
        return False

    raw_pos = row.get(pos_col, "")
    try:
        pos = int(float(raw_pos))
    except (TypeError, ValueError):
        return False

    if start is None:
        return True
    if end is None:
        return pos >= start
    return start <= pos <= end


def main():
    args = parse_args()

    chrom_target = normalize_chrom(args.chrom)
    out_dir = os.path.dirname(args.output)
    done_dir = os.path.dirname(args.done)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if done_dir:
        os.makedirs(done_dir, exist_ok=True)

    with open(args.input, "r", newline="") as in_fh:
        reader = csv.DictReader(in_fh, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError(f"Input file has no header: {args.input}")

        chrom_col = find_column(
            reader.fieldnames,
            ["chrom", "chr", "chromosome", "#chrom"],
        )
        pos_col = find_column(
            reader.fieldnames,
            ["pos", "position", "bp", "base_pair_location"],
        )

        if chrom_col is None:
            raise RuntimeError("Could not find chromosome column in input GWAS file")
        if pos_col is None:
            raise RuntimeError("Could not find position column in input GWAS file")

        kept = 0
        with open(args.output, "w", newline="") as out_fh:
            writer = csv.DictWriter(
                out_fh,
                fieldnames=reader.fieldnames,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            for row in reader:
                if matches_region(
                    row,
                    chrom_col,
                    pos_col,
                    chrom_target,
                    args.start,
                    args.end,
                ):
                    writer.writerow(row)
                    kept += 1

    with open(args.done, "w") as done_fh:
        done_fh.write(
            f"status=ok\nchrom={args.chrom}\nstart={args.start}\nend={args.end}\nrows={kept}\n"
        )

    print(
        f"Extracted {kept} rows from {args.input} to {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
