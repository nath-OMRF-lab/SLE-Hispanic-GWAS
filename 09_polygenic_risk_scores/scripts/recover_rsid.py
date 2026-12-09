#!/usr/bin/env python3
"""recover_rsid.py — Fill in rsIDs for a GWAS summary stats file by CHR:POS
join against a reference SNP list, restricted to just that reference's own
SNP set (e.g. PRS-CS's HapMap3 SNP info file, ~1.1M SNPs) rather than a
full-genome liftover against the ~84M-variant 1000G callset.

Some base GWAS files (e.g. EURFIN.tsv) only carry a chr:pos:allele:allele
"varid" for the vast majority of variants, with a real rsID present for only
a small fraction — not usable as-is, since PRSice/PRS-CS need a SNP
identifier that matches the TARGET genotypes' own rsID-based IDs, and
PRS-CS additionally needs an ID matching its own HapMap3 LD reference
panel's rsIDs specifically. Restricting a base to the HapMap3 SNP set is
already this pipeline's own convention for LDpred2 (see configs/analysis.yml
ldpred2.hm3_map) — recovering rsIDs against that same smaller SNP set here
means ONE augmented file works for PRSice2 and PRS-CS both, rather than
needing two different matching schemes.

Only CHR:POS is used for matching (not alleles) at unambiguous positions;
where the reference has more than one variant at a position (rare
multi-allelic sites), an allele-set match is required and anything
ambiguous is left unrecovered rather than guessed.
"""
import argparse
import sys

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--chr-col", required=True)
    p.add_argument("--pos-col", required=True)
    p.add_argument("--a1-col", required=True)
    p.add_argument("--a2-col", required=True)
    p.add_argument("--ref-file", required=True)
    p.add_argument("--ref-chr-col", default="CHR")
    p.add_argument("--ref-pos-col", default="BP")
    p.add_argument("--ref-snp-col", default="SNP")
    p.add_argument("--ref-a1-col", default="A1")
    p.add_argument("--ref-a2-col", default="A2")
    p.add_argument("--out-col", default="SNP_recovered")
    p.add_argument("--output", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--done", required=True)
    return p.parse_args()


def _norm_chr(s):
    return s.astype(str).str.strip().str.replace("^chr", "", regex=True)


def main():
    args = parse_args()
    lines = []

    def log(msg=""):
        print(msg, flush=True)
        lines.append(msg)

    log(f"[recover_rsid] Loading reference SNP list: {args.ref_file}")
    ref = pd.read_csv(args.ref_file, sep="\t", dtype=str)
    ref["_CHR"] = _norm_chr(ref[args.ref_chr_col])
    ref["_POS"] = pd.to_numeric(ref[args.ref_pos_col], errors="coerce")
    ref = ref[ref["_POS"].notna()].copy()
    ref["_POS"] = ref["_POS"].astype("int64")
    ref["_A1"] = ref[args.ref_a1_col].astype(str).str.upper()
    ref["_A2"] = ref[args.ref_a2_col].astype(str).str.upper()
    log(f"[recover_rsid]   {len(ref):,} reference SNPs")

    dup_pos = ref.duplicated(subset=["_CHR", "_POS"], keep=False)
    ref_unique = ref.loc[~dup_pos, ["_CHR", "_POS", args.ref_snp_col]].rename(
        columns={args.ref_snp_col: args.out_col})
    ref_multi = ref.loc[dup_pos, ["_CHR", "_POS", "_A1", "_A2", args.ref_snp_col]].copy()
    n_multi_pos = ref_multi.drop_duplicates(subset=["_CHR", "_POS"]).shape[0] if len(ref_multi) else 0
    log(f"[recover_rsid]   {len(ref_unique):,} unambiguous CHR:POS, "
        f"{n_multi_pos:,} multi-allelic CHR:POS ({len(ref_multi):,} reference rows)")

    log(f"[recover_rsid] Loading input: {args.input}")
    df = pd.read_csv(args.input, sep="\t", dtype=str, low_memory=False)
    n_total = len(df)
    df["_CHR"] = _norm_chr(df[args.chr_col])
    df["_POS"] = pd.to_numeric(df[args.pos_col], errors="coerce")
    n_no_pos = int(df["_POS"].isna().sum())
    df["_POS"] = df["_POS"].astype("Int64")

    merged = df.merge(ref_unique, on=["_CHR", "_POS"], how="left")
    n_from_unique = int(merged[args.out_col].notna().sum())
    log(f"[recover_rsid] {n_from_unique:,}/{n_total:,} rows matched an unambiguous reference position")

    if len(ref_multi) > 0:
        still_unresolved = merged[args.out_col].isna() & merged["_POS"].notna()
        if still_unresolved.any():
            sub = merged.loc[still_unresolved, ["_CHR", "_POS", args.a1_col, args.a2_col]].copy()
            sub["_A1"] = sub[args.a1_col].astype(str).str.upper()
            sub["_A2"] = sub[args.a2_col].astype(str).str.upper()
            # Match either allele orientation (A1/A2 vs A2/A1) since we're
            # only recovering an ID here, not asserting effect direction.
            hit = sub.merge(
                ref_multi.rename(columns={args.ref_snp_col: args.out_col}),
                on=["_CHR", "_POS"], how="left", suffixes=("", "_ref")
            )
            same_orient = (hit["_A1"] == hit["_A1_ref"]) & (hit["_A2"] == hit["_A2_ref"])
            swap_orient = (hit["_A1"] == hit["_A2_ref"]) & (hit["_A2"] == hit["_A1_ref"])
            hit = hit[same_orient | swap_orient]
            hit = hit[~hit.index.duplicated(keep=False)]  # drop rows matching >1 candidate (still ambiguous)
            merged.loc[hit.index, args.out_col] = hit[args.out_col]

    n_final = int(merged[args.out_col].notna().sum())
    merged = merged.drop(columns=["_CHR", "_POS"])
    merged.to_csv(args.output, sep="\t", index=False)

    log(f"[recover_rsid] Rows with no parseable CHR/POS: {n_no_pos:,}")
    log(f"[recover_rsid] Total rows with a recovered rsID ({args.out_col}): "
        f"{n_final:,}/{n_total:,} ({100.0 * n_final / n_total:.1f}%)")
    log(f"[recover_rsid] Wrote: {args.output}")

    with open(args.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(args.done, "w") as fh:
        fh.write("DONE: recover_rsid\n")
        fh.write(f"Input: {args.input}\n")
        fh.write(f"Reference: {args.ref_file}\n")
        fh.write(f"Output: {args.output}\n")
        fh.write(f"Recovered: {n_final}/{n_total}\n")


if __name__ == "__main__":
    sys.exit(main())
