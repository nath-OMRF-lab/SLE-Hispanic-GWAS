#!/usr/bin/env python3
import argparse
import csv
import os
import sys

COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}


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


def complement(base):
    return "".join(COMPLEMENT.get(ch, "N") for ch in base)


def flip_direction(value):
    s = str(value)
    out = []
    for ch in s:
        if ch == "+":
            out.append("-")
        elif ch == "-":
            out.append("+")
        else:
            out.append(ch)
    return "".join(out)


def parse_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_ref_map(path):
    ref = {}
    with open(path, "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError("Reference region file has no header")

        chrom_col = find_column(reader.fieldnames, ["chrom", "chr"]) 
        pos_col = find_column(reader.fieldnames, ["pos", "position", "bp"])
        a1_col = find_column(reader.fieldnames, ["a1", "alt", "effect_allele"])
        a2_col = find_column(reader.fieldnames, ["a2", "ref", "non_effect_allele"])

        if chrom_col is None or pos_col is None or a1_col is None or a2_col is None:
            raise RuntimeError("Reference file must contain chrom/pos/a1/a2 columns")

        for row in reader:
            chrom = normalize_chrom(row.get(chrom_col, ""))
            pos_raw = row.get(pos_col, "")
            try:
                pos = int(float(pos_raw))
            except (TypeError, ValueError):
                continue
            a1 = normalize_allele(row.get(a1_col, ""))
            a2 = normalize_allele(row.get(a2_col, ""))
            if not a1 or not a2:
                continue
            ref[(chrom, pos)] = (a1, a2)
    return ref


def parse_args():
    parser = argparse.ArgumentParser(
        description="Harmonize GWAS alleles/statistics to reference panel alleles"
    )
    parser.add_argument("--gwas", required=True, help="Region GWAS TSV")
    parser.add_argument("--ref", required=True, help="Reference region TSV")
    parser.add_argument("--output", required=True, help="Harmonized GWAS TSV")
    parser.add_argument("--done", required=True, help="Done marker path")
    return parser.parse_args()


def main():
    args = parse_args()

    out_dir = os.path.dirname(args.output)
    done_dir = os.path.dirname(args.done)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if done_dir:
        os.makedirs(done_dir, exist_ok=True)

    ref_map = load_ref_map(args.ref)

    with open(args.gwas, "r", newline="") as in_fh:
        reader = csv.DictReader(in_fh, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError("GWAS input has no header")

        chrom_col = find_column(reader.fieldnames, ["chrom", "chr", "chromosome", "#chrom"])
        pos_col = find_column(reader.fieldnames, ["pos", "position", "bp", "base_pair_location"])
        ea_col = find_column(reader.fieldnames, ["ea", "effect_allele", "effectallele", "a1", "alt"])
        nea_col = find_column(
            reader.fieldnames,
            ["nea", "non_effect_allele", "other_allele", "otherallele", "a2", "ref"],
        )

        if chrom_col is None or pos_col is None or ea_col is None or nea_col is None:
            raise RuntimeError("GWAS file must contain chrom/pos/ea/nea columns")

        beta_cols = [
            c for c in reader.fieldnames if c.lower() in {"beta", "effect", "logor", "z", "zscore", "t", "score"}
        ]
        or_cols = [c for c in reader.fieldnames if c.lower() in {"or", "odds_ratio"}]
        af_cols = [
            c for c in reader.fieldnames
            if c.lower() in {"eaf", "af", "a1freq", "effect_allele_freq", "effect_allele_frequency"}
        ]
        other_af_cols = [
            c for c in reader.fieldnames
            if c.lower() in {"neaf", "other_allele_freq", "other_allele_frequency"}
        ]
        direction_col = find_column(reader.fieldnames, ["direction"])

        output_fields = list(reader.fieldnames)
        if "harmonize_action" not in output_fields:
            output_fields.append("harmonize_action")

        stats = {
            "total": 0,
            "matched": 0,
            "flipped": 0,
            "strand_flip": 0,
            "strand_flip_and_effect_flip": 0,
            "missing_in_ref": 0,
            "dropped_allele_mismatch": 0,
            "written": 0,
        }

        with open(args.output, "w", newline="") as out_fh:
            writer = csv.DictWriter(
                out_fh,
                fieldnames=output_fields,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()

            for row in reader:
                stats["total"] += 1
                chrom = normalize_chrom(row.get(chrom_col, ""))
                pos_raw = row.get(pos_col, "")
                try:
                    pos = int(float(pos_raw))
                except (TypeError, ValueError):
                    stats["dropped_allele_mismatch"] += 1
                    continue

                ref = ref_map.get((chrom, pos))
                if ref is None:
                    stats["missing_in_ref"] += 1
                    continue

                ref_a1, ref_a2 = ref
                ea = normalize_allele(row.get(ea_col, ""))
                nea = normalize_allele(row.get(nea_col, ""))

                action = None
                effect_flip = False

                if ea == ref_a1 and nea == ref_a2:
                    action = "match"
                    stats["matched"] += 1
                elif ea == ref_a2 and nea == ref_a1:
                    action = "flip_effect"
                    effect_flip = True
                    stats["flipped"] += 1
                elif complement(ea) == ref_a1 and complement(nea) == ref_a2:
                    action = "strand_flip"
                    stats["strand_flip"] += 1
                elif complement(ea) == ref_a2 and complement(nea) == ref_a1:
                    action = "strand_flip_effect_flip"
                    effect_flip = True
                    stats["strand_flip_and_effect_flip"] += 1
                else:
                    stats["dropped_allele_mismatch"] += 1
                    continue

                if effect_flip:
                    for col in beta_cols:
                        v = parse_float(row.get(col, ""))
                        if v is not None:
                            row[col] = str(-v)
                    for col in or_cols:
                        v = parse_float(row.get(col, ""))
                        if v is not None and v != 0:
                            row[col] = str(1.0 / v)
                    for col in af_cols:
                        v = parse_float(row.get(col, ""))
                        if v is not None:
                            row[col] = str(1.0 - v)
                    for col in other_af_cols:
                        v = parse_float(row.get(col, ""))
                        if v is not None:
                            row[col] = str(1.0 - v)
                    if direction_col is not None:
                        row[direction_col] = flip_direction(row.get(direction_col, ""))

                row[ea_col] = ref_a1
                row[nea_col] = ref_a2
                row["harmonize_action"] = action
                writer.writerow(row)
                stats["written"] += 1

    with open(args.done, "w") as done_fh:
        for key in [
            "status",
            "total",
            "written",
            "matched",
            "flipped",
            "strand_flip",
            "strand_flip_and_effect_flip",
            "missing_in_ref",
            "dropped_allele_mismatch",
        ]:
            if key == "status":
                done_fh.write("status=ok\n")
            else:
                done_fh.write("{k}={v}\n".format(k=key, v=stats[key]))

    print(
        "Harmonized {written}/{total} rows from {gwas}".format(
            written=stats["written"],
            total=stats["total"],
            gwas=args.gwas,
        ),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
