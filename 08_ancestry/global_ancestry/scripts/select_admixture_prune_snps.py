#!/usr/bin/env python3
"""Select a fixed-size, evenly spaced, LD-pruned SNP set for ADMIXTURE.

Takes a plink .bim file plus a plink --indep-pairwise `.prune.in` list,
allocates a target total SNP count across chromosomes proportional to how
many LD-pruned SNPs each chromosome contributed, then picks that many SNPs
per chromosome evenly spaced by position (not randomly clustered).
"""
import argparse
import sys
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bim", required=True)
    p.add_argument("--prune-in", required=True)
    p.add_argument("--target-snps", type=int, required=True)
    p.add_argument("--output", required=True)
    return p.parse_args()


def evenly_spaced_indices(n, k):
    if k >= n:
        return list(range(n))
    if k <= 1:
        return [n // 2]
    seen = []
    used = set()
    for i in range(k):
        idx = round(i * (n - 1) / (k - 1))
        if idx not in used:
            used.add(idx)
            seen.append(idx)
    if len(seen) < k:
        for idx in range(n):
            if len(seen) >= k:
                break
            if idx not in used:
                used.add(idx)
                seen.append(idx)
    return sorted(seen)


def main():
    args = parse_args()

    with open(args.prune_in) as f:
        keep_ids = {line.strip() for line in f if line.strip()}

    by_chrom = defaultdict(list)
    with open(args.bim) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                parts = line.split()
            chrom, snp_id, _cm, pos = parts[0], parts[1], parts[2], parts[3]
            if snp_id in keep_ids:
                by_chrom[chrom].append((int(pos), snp_id))

    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda t: t[0])

    total = sum(len(v) for v in by_chrom.values())
    if total == 0:
        sys.exit("No prune.in SNPs found in bim file - check inputs")

    target = args.target_snps
    if target >= total:
        selected = [snp_id for v in by_chrom.values() for _pos, snp_id in v]
        print(f"Requested {target} >= available pruned SNPs {total}; keeping all {total}.", file=sys.stderr)
    else:
        chroms = sorted(by_chrom.keys())
        raw_quota = {c: len(by_chrom[c]) * target / total for c in chroms}
        quota = {c: int(raw_quota[c]) for c in chroms}
        remainder = target - sum(quota.values())
        order = sorted(chroms, key=lambda c: raw_quota[c] - quota[c], reverse=True)
        for c in order[:remainder]:
            quota[c] += 1

        selected = []
        for c in chroms:
            n = len(by_chrom[c])
            k = min(quota[c], n)
            idxs = evenly_spaced_indices(n, k)
            selected.extend(by_chrom[c][i][1] for i in idxs)

        print(f"Total LD-pruned SNPs: {total}. Target: {target}. Selected: {len(selected)}.", file=sys.stderr)
        for c in chroms:
            print(f"  chr{c}: pruned={len(by_chrom[c])} selected={quota[c]}", file=sys.stderr)

    with open(args.output, "w") as f:
        for snp_id in selected:
            f.write(snp_id + "\n")


if __name__ == "__main__":
    main()
