#!/usr/bin/env bash
#SBATCH --job-name=dedup-find-duplicates
#SBATCH --partition=<your_partition>
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/find_duplicates_%j.out
#SBATCH --error=logs/find_duplicates_%j.err
#
# run_duplicate_check.sbatch -- cross-cohort genetic duplicate detection
# (LAMR, CLM, MEX, MEX123, YUC), KING-robust kinship on a common LD-pruned
# SNP panel merged across all 5 cohorts. Produces results/duplication_report.xlsx
# (Duplication_Matrix, Case_Duplicates, Control_Duplicates, Summary,
# Duplicate_Pairs_Detail sheets).
#
# Inputs: the raw (pre-deduplication) PLINK 1.9 filesets of each cohort, GRCh37.
# Article: MEX = MEX1, MEX123 = MEX2.
#
# Usage: edit the path placeholders, then from this folder: sbatch run_duplicate_check.sbatch

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"

mkdir -p logs results results/work

module load python/3.10 2>/dev/null || true   # python3 with pandas and openpyxl

# Pass absolute paths of both binaries (on some clusters the plink 1.9 and
# plink2 modules belong to the same module family and cannot be loaded together).
PLINK19_BIN=path/to/plink      # PLINK 1.9 (article run: v1.90b3w): merge, LD pruning
PLINK2_BIN=path/to/plink2      # PLINK 2.0 (article run: v2.00a3.3LM): --make-king-table

python3 find_duplicates.py \
    --cohort LAMR=path/to/LAMR/raw \
    --cohort CLM=path/to/CLM/raw \
    --cohort MEX=path/to/MEX/raw \
    --cohort MEX123=path/to/MEX123/raw \
    --cohort YUC=path/to/YUC/raw \
    --plink "$PLINK19_BIN" --plink2 "$PLINK2_BIN" \
    --work-dir results/work \
    --out-xlsx results/duplication_report.xlsx
