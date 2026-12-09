#!/usr/bin/env python
"""
scripts/select_pcs.py

Stage 7: PC selection. Reads PLINK's .eigenval output, computes the
proportion of variance each PC explains, and picks the smallest number of
leading PCs K whose cumulative variance explained exceeds
--variance-threshold (e.g. 0.80 = 80%). Writes a PLINK-compatible
covariate file (FID IID PC1..PCK, no header, for use with
--covar/--covar-number) containing just those columns from the .eigenvec
file, plus a JSON summary of the variance decomposition.

Example:
    python scripts/select_pcs.py \
        --eigenvec results/pca/LAMR_3pc.eigenvec \
        --eigenval results/pca/LAMR_3pc.eigenval \
        --variance-threshold 0.80 \
        --out-covar results/pca/LAMR_3pc.covariates.txt \
        --summary-json results/pca/LAMR_3pc.selected_pcs.json
"""
import argparse
import json
import logging

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--eigenvec", required=True, help="PLINK .eigenvec file")
    p.add_argument("--eigenval", required=True, help="PLINK .eigenval file")
    p.add_argument("--variance-threshold", type=float, required=True, help="Cumulative variance-explained target, e.g. 0.80")
    p.add_argument("--n-pcs", type=int, default=None, help="Force exactly this many leading PCs instead of variance-threshold selection (variance is still reported)")
    p.add_argument("--out-covar", required=True, help="Output PLINK covariate file (FID IID PC1..PCK)")
    p.add_argument("--summary-json", required=True, help="Where to write the variance-decomposition summary JSON")
    return p.parse_args()


def select_k(eigenvalues, threshold, forced_k=None):
    total = sum(eigenvalues)
    proportions = [ev / total for ev in eigenvalues]
    cumulative = []
    running = 0.0
    for prop in proportions:
        running += prop
        cumulative.append(running)
    if forced_k is not None:
        return min(forced_k, len(eigenvalues)), proportions, cumulative
    for k, cum in enumerate(cumulative, start=1):
        if cum >= threshold:
            return k, proportions, cumulative
    return len(eigenvalues), proportions, cumulative


def main():
    args = parse_args()

    with open(args.eigenval) as fh:
        eigenvalues = [float(line.strip()) for line in fh if line.strip()]

    k, proportions, cumulative = select_k(eigenvalues, args.variance_threshold, args.n_pcs)
    if args.n_pcs is not None:
        logger.info(
            "PC selection: %d PCs available, K=%d FORCED (explains %.2f%% cumulative variance)",
            len(eigenvalues), k, cumulative[k - 1] * 100,
        )
    else:
        logger.info(
            "PC selection: %d PCs available, K=%d needed to reach %.0f%% cumulative variance (actual %.2f%%)",
            len(eigenvalues), k, args.variance_threshold * 100, cumulative[k - 1] * 100,
        )

    with open(args.eigenvec) as fh, open(args.out_covar, "w") as out:
        n_samples = 0
        for line in fh:
            fields = line.strip().split()
            fid, iid = fields[0], fields[1]
            pcs = fields[2:2 + k]
            out.write(" ".join([fid, iid] + pcs) + "\n")
            n_samples += 1
    logger.info("PC selection: wrote covariate file with %d samples x %d PCs -> %s", n_samples, k, args.out_covar)

    summary = {
        "stage": "select_pcs",
        "num_pcs_available": len(eigenvalues),
        "num_pcs_selected": k,
        "forced_n_pcs": args.n_pcs,
        "variance_threshold": args.variance_threshold,
        "cumulative_variance_at_k": cumulative[k - 1],
        "proportion_variance_per_pc": proportions,
        "cumulative_variance_per_pc": cumulative,
    }
    with open(args.summary_json, "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
