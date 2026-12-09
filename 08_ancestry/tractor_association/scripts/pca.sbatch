#!/bin/bash
# PCA covariates of the local-ancestry models (article: PLINK 1.9, --maf 0.01, --indep-pairwise 200 50 0.2, --pca 10,
# on the 8,484 individuals of the association analyses).
# Usage: LA_RESULTS_DIR=... KEEP=path/to/hisp_gwas_8484_lf.keep sbatch pca.sbatch <plink_prefix>
#   <plink_prefix>: the RFMix input panel (local_ancestry_inference/prep_rfmix_input.sh output)
# Output: $LA_RESULTS_DIR/pca/hisp_yuc_pca.eigenvec
#SBATCH --job-name=la_pca
#SBATCH --output=logs/pca_%j.out
#SBATCH --error=logs/pca_%j.err
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --time=03:00:00
set -euo pipefail
BFILE=$1
OUT=$LA_RESULTS_DIR/pca/hisp_yuc
mkdir -p $(dirname $OUT)
module load plink2/1.90b3w 2>/dev/null || true   # PLINK 1.90b3w as "plink" on PATH
plink --bfile "$BFILE" --keep "$KEEP" --maf 0.01 --indep-pairwise 200 50 0.2 --allow-no-sex --threads 8 --out "${OUT}_prune"
plink --bfile "$BFILE" --keep "$KEEP" --extract "${OUT}_prune.prune.in" --pca 10 --allow-no-sex --threads 8 --out "${OUT}_pca"
wc -l "${OUT}_pca.eigenvec"
