#!/bin/bash
# Local-ancestry association scan (AMR vs EUR haplotype, 10 PCs) at the first Tractor marker of every 10-kb bin across the
# inferred regions (Figure 3B). One array task per (run, chromosome) of config/la_tasks.txt.
# Usage: LA_RESULTS_DIR=... CODE_DIR=path/to/tractor_association sbatch --array=0-30 la_scan.sbatch
# Afterwards merge the per-task tables (a bin covered by two runs kept once):
#   python merge_la_scan.py $LA_RESULTS_DIR/la_scan <out dir>   -> <out dir>/la_scan_all.tsv
#SBATCH --job-name=la_scan
#SBATCH --output=logs/la_scan_%a_%j.out
#SBATCH --error=logs/la_scan_%a_%j.err
#SBATCH --mem=6G
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
set -euo pipefail
module load python/3.10.2 2>/dev/null || true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
TASK=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $CODE_DIR/config/la_tasks.txt)
src=${TASK%%:*}; c=${TASK##*:}
OUT=$LA_RESULTS_DIR/la_scan; mkdir -p $OUT
python3 $CODE_DIR/scripts/la_scan.py $src $c $OUT/$src.chr$c.tsv 10000
