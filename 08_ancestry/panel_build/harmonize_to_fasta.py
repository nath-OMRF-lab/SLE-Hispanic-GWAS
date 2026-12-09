#!/usr/bin/env python3
"""Harmonize a PLINK .bim (GRCh37 positions, chr 1-22) to the GRCh37 reference FASTA.

Per variant (in this order):
  invalid       alleles not single A/C/G/T, or A1 == A2                 -> drop
  dup_position  more than one record at the same chr:pos (multi-allelic
                splits, duplicates)                                       -> drop all records at that position, except at a
                --force position, where the one record whose allele pair equals the given pair (or its complement) is kept
  ambiguous     strand-ambiguous pair (A/T, C/G)                          -> drop; with --keep-ambiguous instead:
                amb_ref_a2 / amb_ref_a1 (FASTA base = A2 / A1; no flip)   -> keep;  amb_mismatch -> drop
  out_of_range  position beyond the end of the GRCh37 chromosome           -> drop
  ref_N         FASTA base is not A/C/G/T                                 -> drop
  ref_a2        FASTA base == A2                                          -> keep (REF = A2)
  ref_a1        FASTA base == A1                                          -> keep (REF = A1; A1/A2 order swapped later)
  flip          FASTA base == complement of A1 or A2 (non-ambiguous only) -> keep, strand-flip, REF = FASTA base
  ref_mismatch  neither allele nor its complement equals the FASTA base   -> drop
Outputs: <out>.keep (IDs), <out>.flip (IDs), <out>.ref (ID REF, after flip), <out>.rename (old ID, chr:pos:REF:ALT),
<out>.ambiguous (new IDs of kept A/T, C/G SNVs), <out>.forced (new IDs kept at --force positions), <out>.summary.tsv
"""
import argparse
import numpy as np
import pandas as pd
import pyfaidx

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}

ap = argparse.ArgumentParser()
ap.add_argument("--bim", required=True)
ap.add_argument("--fasta", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--keep-ambiguous", action="store_true")
ap.add_argument("--force", help="tsv: chr pos alleleA alleleB (lead SNVs; no header)")
ap.add_argument("--chr-prefix", default="")  # Ensembl GRCh37 FASTA: contigs 1..22
a = ap.parse_args()

bim = pd.read_csv(a.bim, sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"],
                  dtype={"chr": str, "id": str, "a1": str, "a2": str, "pos": np.int64}, engine="c")
n0 = len(bim)
bim["cat"] = ""
valid = bim.a1.isin(list("ACGT")) & bim.a2.isin(list("ACGT")) & (bim.a1 != bim.a2) & bim.chr.isin([str(i) for i in range(1, 23)])
bim.loc[~valid, "cat"] = "invalid"
dup = bim.duplicated(["chr", "pos"], keep=False)
bim["forced"] = False
if a.force:
    fo = pd.read_csv(a.force, sep="\t", header=None, names=["chr", "pos", "x", "y"], dtype=str)
    fset = {}
    for r in fo.itertuples():
        fset[(r.chr, int(r.pos))] = {frozenset([r.x, r.y]), frozenset([COMP.get(r.x, "?"), COMP.get(r.y, "?")])}
    isf = np.array([(c, p) in fset and frozenset([x, y]) in fset[(c, p)]
                    for c, p, x, y in zip(bim.chr, bim.pos, bim.a1, bim.a2)])
    bim["forced"] = isf
    fsub = bim[isf]
    uniq_forced = fsub.index[~fsub.duplicated(["chr", "pos"], keep=False)]
    dup = dup & ~bim.index.isin(uniq_forced)
bim.loc[(bim.cat == "") & dup, "cat"] = "dup_position"
amb = (bim.a1 + bim.a2).isin(["AT", "TA", "CG", "GC"])
if not a.keep_ambiguous:
    bim.loc[(bim.cat == "") & amb, "cat"] = "ambiguous"

fa = pyfaidx.Fasta(a.fasta, as_raw=True, sequence_always_upper=True)
bim["refbase"] = "N"
for c, idx in bim[bim.cat == ""].groupby("chr").groups.items():
    seq = np.frombuffer(fa[a.chr_prefix + c][:].upper().encode(), dtype="S1")
    pos = bim.loc[idx, "pos"].to_numpy()
    inr = (pos >= 1) & (pos <= len(seq))
    rb = np.full(len(pos), "O", dtype=object)   # O = position outside the GRCh37 chromosome
    rb[inr] = seq[pos[inr] - 1].astype(str)
    bim.loc[idx, "refbase"] = rb

r = bim.refbase
c1 = bim.a1.map(COMP)
c2 = bim.a2.map(COMP)
todo = bim.cat == ""
bim.loc[todo & (r == "O"), "cat"] = "out_of_range"
todo = bim.cat == ""
bim.loc[todo & ~r.isin(list("ACGT")), "cat"] = "ref_N"
todo = (bim.cat == "") & amb
bim.loc[todo & (r == bim.a2), "cat"] = "amb_ref_a2"
bim.loc[todo & (r == bim.a1), "cat"] = "amb_ref_a1"
bim.loc[(bim.cat == "") & amb, "cat"] = "amb_mismatch"
todo = bim.cat == ""
bim.loc[todo & (r == bim.a2), "cat"] = "ref_a2"
bim.loc[todo & (r == bim.a1), "cat"] = "ref_a1"
todo = bim.cat == ""
bim.loc[todo & ((r == c1) | (r == c2)), "cat"] = "flip"
bim.loc[bim.cat == "", "cat"] = "ref_mismatch"

keep = bim.cat.isin(["ref_a2", "ref_a1", "flip", "amb_ref_a2", "amb_ref_a1"])
k = bim[keep].copy()
fl = k.cat == "flip"
k["A1f"] = np.where(fl, k.a1.map(COMP), k.a1)
k["A2f"] = np.where(fl, k.a2.map(COMP), k.a2)
k["REF"] = k.refbase
k["ALT"] = np.where(k.A1f == k.REF, k.A2f, k.A1f)
assert ((k.A1f == k.REF) | (k.A2f == k.REF)).all()
k["newid"] = k.chr + ":" + k.pos.astype(str) + ":" + k.REF + ":" + k.ALT
assert not k.id.duplicated().any(), "duplicate input IDs among kept variants"
assert not k.newid.duplicated().any()
k.id.to_csv(a.out + ".keep", index=False, header=False)
k.loc[fl, "id"].to_csv(a.out + ".flip", index=False, header=False)
k[["id", "REF"]].to_csv(a.out + ".ref", sep="\t", index=False, header=False)
k[["id", "newid"]].to_csv(a.out + ".rename", sep="\t", index=False, header=False)
k.loc[k.cat.str.startswith("amb_"), "newid"].to_csv(a.out + ".ambiguous", index=False, header=False)
k.loc[k.forced, "newid"].to_csv(a.out + ".forced", index=False, header=False)
cats = ["invalid", "dup_position", "ambiguous", "out_of_range", "ref_N", "ref_mismatch", "amb_mismatch",
        "ref_a2", "ref_a1", "flip", "amb_ref_a2", "amb_ref_a1"]
s = bim.cat.value_counts().reindex(cats, fill_value=0)
with open(a.out + ".summary.tsv", "w") as f:
    f.write(f"input\t{n0}\n")
    for kk, v in s.items():
        f.write(f"{kk}\t{v}\n")
    f.write(f"kept\t{int(keep.sum())}\n")
    f.write(f"kept_at_forced_positions\t{int(k.forced.sum())}\n")
    f.write(f"forced_records_in_input\t{int(bim.forced.sum())}\n")
print(open(a.out + ".summary.tsv").read())
