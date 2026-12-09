#!/usr/bin/env python3
import argparse
import os
import sys


def normalize_chrom(value):
    v = str(value).strip()
    if v.lower().startswith("chr"):
        v = v[3:]
    return v


def parse_int_or_none(value):
    if value is None:
        return None
    s = str(value).strip()
    if s == "" or s.lower() == "none":
        return None
    return int(s)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract reference panel BIM variants for a chromosome region"
    )
    parser.add_argument("--bim", required=True, help="Input PLINK BIM file")
    parser.add_argument("--output", required=True, help="Output TSV file")
    parser.add_argument("--done", required=True, help="Done marker path")
    parser.add_argument("--chrom", required=True, help="Chromosome value")
    parser.add_argument("--start", default=None, help="Start position (inclusive)")
    parser.add_argument("--end", default=None, help="End position (inclusive)")
    return parser.parse_args()


def in_region(chrom_val, pos, chrom_target, start, end):
    if normalize_chrom(chrom_val) != chrom_target:
        return False
    if start is None:
        return True
    if end is None:
        return pos >= start
    return start <= pos <= end


def main():
    args = parse_args()
    chrom_target = normalize_chrom(args.chrom)
    start = parse_int_or_none(args.start)
    end = parse_int_or_none(args.end)

    out_dir = os.path.dirname(args.output)
    done_dir = os.path.dirname(args.done)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if done_dir:
        os.makedirs(done_dir, exist_ok=True)

    kept = 0
    with open(args.bim, "r") as in_fh, open(args.output, "w") as out_fh:
        out_fh.write("chrom\tpos\tsnp\tcm\ta1\ta2\n")
        for line in in_fh:
            parts = line.strip().split()
            if len(parts) < 6:
                continue
            chrom, snp, cm, pos_raw, a1, a2 = parts[:6]
            try:
                pos = int(float(pos_raw))
            except ValueError:
                continue
            if in_region(chrom, pos, chrom_target, start, end):
                out_fh.write(
                    "{chrom}\t{pos}\t{snp}\t{cm}\t{a1}\t{a2}\n".format(
                        chrom=normalize_chrom(chrom),
                        pos=pos,
                        snp=snp,
                        cm=cm,
                        a1=a1.upper(),
                        a2=a2.upper(),
                    )
                )
                kept += 1

    with open(args.done, "w") as done_fh:
        done_fh.write(
            "status=ok\nchrom={chrom}\nstart={start}\nend={end}\nrows={rows}\n".format(
                chrom=args.chrom,
                start=args.start,
                end=args.end,
                rows=kept,
            )
        )

    print(
        "Extracted {rows} reference variants from {bim} to {out}".format(
            rows=kept,
            bim=args.bim,
            out=args.output,
        ),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
