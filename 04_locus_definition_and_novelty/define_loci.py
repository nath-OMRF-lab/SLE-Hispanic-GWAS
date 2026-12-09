#!/usr/bin/env python
"""Define GWAS loci by PLINK LD clumping and interval merging (standalone; in-house).

The locus-definition step used for the SLE meta-analyses, written as an independent script so the Methods do
not depend on any unpublished tool. Same algorithm and defaults as the pipeline it was taken from:

  A. Pre-filter summary statistics to P <= max(5e-3, clump-p2); group by chromosome.
  B. Keep variants present in the LD reference panel (matched by chromosome:position) and take the panel's
     variant ID, so PLINK can find them.
  C. Seeds: P <= 5e-8. Chromosomes without a seed are dropped.
  D. PLINK 1.9 --clump per chromosome: --clump-p1 5e-8 --clump-p2 5e-3 --clump-r2 0.6 --clump-kb 250.
     A clump spans its index SNP and the positions of its member SNPs (SP2 column).
  E. Clumps whose intervals lie within 250 kb of each other are merged into one locus; the locus keeps the
     smallest P as its top SNP.
  F. Loci are numbered in chromosome / position order. A 200 kb padding on each side gives the window used
     for downstream locus-level analyses (reported as padded_start / padded_end; locus bounds are unpadded).

Manual splits (check-split): when a locus is split by hand, the parts must not overlap, must lie >= 250 kb
apart, and no cross-part variant pair (up to 10 random variants per part) may have LD r2 > 0.2 in the panel.

Usage:
  python define_loci.py define --gwas metal.result --chr Chromosome --pos Position --p P-value --id MarkerName \
      --bfile refpanel/Hispanic --plink plink.exe --out loci.tsv [--compare previous_loci.tsv]
  python define_loci.py check-split --bfile refpanel/Hispanic --plink plink.exe --chr 6 \
      --regions 36000000-36300000,36600000-36900000
2026-10-19.
"""
import argparse
import csv
import os
import random
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

DEFAULTS = dict(pre_filter_p=5e-3, lead_p=5e-8, clump_p2=5e-3, clump_r2=0.6, clump_kb=250,
                merge_bp=250_000, min_snps=1, padding_bp=200_000, split_min_bp=250_000, split_r2=0.2)


def chr_key(c):
    c = str(c).replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, {"X": 23, "Y": 24, "MT": 25}.get(c, 99))


# ------------------------------------------------------------------ A-C ----------------------
def read_candidates(path, c_chr, c_pos, c_p, c_id, p_max):
    by_chr = defaultdict(list)
    with open(path, encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_chr, i_pos, i_p = hdr.index(c_chr), hdr.index(c_pos), hdr.index(c_p)
        i_id = hdr.index(c_id) if c_id in hdr else -1
        n = 0
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n += 1
            try:
                p, pos = float(f[i_p]), int(f[i_pos])
            except (ValueError, IndexError):
                continue
            if p <= 0 or p > p_max:
                continue
            ch = f[i_chr].strip()
            by_chr[ch].append({"id": f[i_id].strip() if i_id >= 0 else f"{ch}:{pos}", "chr": ch, "pos": pos, "p": p})
    print(f"[A] {n:,} lines; {sum(map(len, by_chr.values())):,} with P <= {p_max:g}")
    return by_chr


def match_panel(by_chr, bfile):
    wanted = {ch: {s["pos"] for s in snps} for ch, snps in by_chr.items()}
    pos_to_id = defaultdict(dict)
    with open(bfile + ".bim", encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 4 and f[0] in wanted:
                pos = int(f[3])
                if pos in wanted[f[0]] and pos not in pos_to_id[f[0]]:
                    pos_to_id[f[0]][pos] = f[1]
    kept = {}
    for ch, snps in by_chr.items():
        m = pos_to_id.get(ch, {})
        if not m:  # no panel positions for this chromosome: keep all, as the original does
            kept[ch] = snps
            continue
        out = []
        for s in snps:
            if s["pos"] in m:
                s["id"] = m[s["pos"]]
                out.append(s)
        if out:
            kept[ch] = out
    print(f"[B] after panel match: {sum(map(len, kept.values())):,}")
    return kept


# ------------------------------------------------------------------ D ------------------------
def clump(by_chr, a, tmp):
    clumps = []
    for ch in sorted(by_chr, key=chr_key):
        snps = by_chr[ch]
        if not any(s["p"] <= a.lead_p for s in snps):
            continue
        assoc = tmp / f"chr{ch}.assoc"
        with assoc.open("w") as fh:
            fh.write("SNP\tP\n")
            for s in snps:
                fh.write(f"{s['id']}\t{s['p']:.6e}\n")
        out = tmp / f"clump_chr{ch}"
        cmd = [a.plink, "--bfile", a.bfile, "--clump", str(assoc), "--clump-snp-field", "SNP", "--clump-field", "P",
               "--clump-p1", str(a.lead_p), "--clump-p2", str(a.clump_p2), "--clump-r2", str(a.clump_r2),
               "--clump-kb", str(a.clump_kb), "--chr", ch, "--allow-extra-chr", "--memory", "6000",
               "--out", str(out), "--silent"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            print(f"[D] chr{ch}: PLINK exit {r.returncode}: {r.stderr[-300:]}", file=sys.stderr)
        f = Path(str(out) + ".clumped")
        if not f.exists():
            continue
        pos_of = {s["id"]: s["pos"] for s in snps}
        n0 = len(clumps)
        for line in f.read_text().splitlines()[1:]:
            fld = line.split()
            if len(fld) < 5:
                continue
            lo = hi = int(fld[3])
            members = 1
            if len(fld) >= 12 and fld[11] != "NONE":
                for m in fld[11].replace("(1)", "").replace("(2)", "").split(","):
                    if m.strip() in pos_of:
                        lo, hi = min(lo, pos_of[m.strip()]), max(hi, pos_of[m.strip()])
                        members += 1
            clumps.append({"chr": ch, "start": lo, "end": hi, "lead": fld[2], "p": float(fld[4]), "n": members})
        print(f"[D] chr{ch}: {len(clumps) - n0} clumps")
    return clumps


# ------------------------------------------------------------------ E-F ----------------------
def merge(clumps, merge_bp, min_snps):
    loci = []
    by = defaultdict(list)
    for c in clumps:
        by[c["chr"]].append(c)
    for ch in sorted(by, key=chr_key):
        cs = sorted(by[ch], key=lambda c: c["start"])
        cur = dict(cs[0])
        for c in cs[1:]:
            if c["start"] - cur["end"] <= merge_bp:
                cur["end"] = max(cur["end"], c["end"])
                cur["n"] += c["n"]
                if c["p"] < cur["p"]:
                    cur["p"], cur["lead"] = c["p"], c["lead"]
            else:
                if cur["n"] >= min_snps:
                    loci.append(cur)
                cur = dict(c)
        if cur["n"] >= min_snps:
            loci.append(cur)
    loci.sort(key=lambda l: (chr_key(l["chr"]), l["start"]))
    return loci


def write(loci, out, padding):
    cols = ["genomic_locus", "meta_chr", "meta_start", "meta_end", "size_bp", "top_snp", "top_p", "n_snps",
            "padded_start", "padded_end"]
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for i, l in enumerate(loci, 1):
            w.writerow([i, l["chr"], l["start"], l["end"], l["end"] - l["start"] + 1, l["lead"], f"{l['p']:.4e}",
                        l["n"], max(1, l["start"] - padding), l["end"] + padding])


def compare(loci, previous, out):
    prev = list(csv.DictReader(open(previous, encoding="utf-8"), delimiter="\t"))
    rows, same = [], 0
    for p in prev:
        ch, s, e = p["meta_chr"], int(p["meta_start"]), int(p["meta_end"])
        hit = [l for l in loci if l["chr"] == ch and l["start"] <= e and s <= l["end"]]
        exact = any(l["start"] == s and l["end"] == e and l["lead"] == p.get("top_snp") for l in hit)
        same += exact
        rows.append({"previous_locus": f"{ch}:{s}-{e}", "previous_top_snp": p.get("top_snp", ""),
                     "reproduced": "; ".join(f"{l['chr']}:{l['start']}-{l['end']} ({l['lead']})" for l in hit) or "none",
                     "identical": "yes" if exact else "no"})
    extra = [l for l in loci if not any(l["chr"] == p["meta_chr"] and l["start"] <= int(p["meta_end"])
                                        and int(p["meta_start"]) <= l["end"] for p in prev)]
    for l in extra:
        rows.append({"previous_locus": "none", "previous_top_snp": "", "identical": "no (new)",
                     "reproduced": f"{l['chr']}:{l['start']}-{l['end']} ({l['lead']})"})
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"[compare] {same} of {len(prev)} previous loci reproduced exactly (bounds and top SNP); "
          f"{len(extra)} new; written {out}")


# ------------------------------------------------------------------ manual split check -------
def check_split(a):
    regions = sorted((int(x.split("-")[0]), int(x.split("-")[1])) for x in a.regions.split(","))
    problems = []
    for (s1, e1), (s2, e2) in zip(regions, regions[1:]):
        if e1 > s2:
            problems.append(f"regions {s1}-{e1} and {s2}-{e2} overlap")
        elif s2 - e1 < a.split_min_bp:
            problems.append(f"regions {s1}-{e1} and {s2}-{e2} are only {s2 - e1:,} bp apart (minimum {a.split_min_bp:,})")
    ids = defaultdict(list)
    with open(a.bfile + ".bim", encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if f[0] == a.chr:
                pos = int(f[3])
                for k, (s, e) in enumerate(regions):
                    if s <= pos <= e:
                        ids[k].append(f[1])
    rng = random.Random(42)
    with tempfile.TemporaryDirectory() as td:
        for i in range(len(regions)):
            for j in range(i + 1, len(regions)):
                A = rng.sample(ids[i], min(10, len(ids[i])))
                B = rng.sample(ids[j], min(10, len(ids[j])))
                if not A or not B:
                    continue
                ex = Path(td) / "snps.txt"
                ex.write_text("\n".join(A + B) + "\n")
                out = Path(td) / "ld"
                subprocess.run([a.plink, "--bfile", a.bfile, "--extract", str(ex), "--r2", "--ld-window-r2", "0",
                                "--ld-window", "99999", "--ld-window-kb", "100000", "--out", str(out), "--silent"],
                               capture_output=True)
                f = Path(str(out) + ".ld")
                for line in (f.read_text().splitlines()[1:] if f.exists() else []):
                    x = line.split()
                    if ((x[2] in A and x[5] in B) or (x[2] in B and x[5] in A)) and float(x[6]) > a.split_r2:
                        problems.append(f"cross-region LD r2 {float(x[6]):.2f} between {x[2]} and {x[5]}")
    print("split OK" if not problems else "split NOT valid:\n  " + "\n  ".join(problems))
    return 0 if not problems else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("define")
    d.add_argument("--gwas", required=True)
    d.add_argument("--chr", default="Chromosome")
    d.add_argument("--pos", default="Position")
    d.add_argument("--p", default="P-value")
    d.add_argument("--id", default="MarkerName")
    d.add_argument("--out", required=True)
    d.add_argument("--compare")
    c = sub.add_parser("check-split")
    c.add_argument("--chr", required=True)
    c.add_argument("--regions", required=True, help="start-end,start-end (bp, same build as the panel)")
    for p in (d, c):
        p.add_argument("--bfile", required=True, help="PLINK LD reference panel prefix")
        p.add_argument("--plink", default="plink")
        for k, v in DEFAULTS.items():
            p.add_argument("--" + k.replace("_", "-"), type=type(v), default=v)
    a = ap.parse_args()
    if a.cmd == "check-split":
        return check_split(a)
    by_chr = read_candidates(a.gwas, a.chr, a.pos, a.p, a.id, max(a.pre_filter_p, a.clump_p2))
    by_chr = match_panel(by_chr, a.bfile)
    seeds = sum(1 for v in by_chr.values() for s in v if s["p"] <= a.lead_p)
    print(f"[C] seeds P <= {a.lead_p:g}: {seeds}")
    with tempfile.TemporaryDirectory() as td:
        clumps = clump(by_chr, a, Path(td))
    loci = merge(clumps, a.merge_bp, a.min_snps)
    write(loci, a.out, a.padding_bp)
    print(f"[E-F] {len(clumps)} clumps -> {len(loci)} loci; written {a.out}")
    if a.compare:
        compare(loci, a.compare, re.sub(r"\.tsv$", "", a.out) + ".compare.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
