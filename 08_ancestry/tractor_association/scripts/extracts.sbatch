#!/bin/bash
# Per-locus extracts for the per-allele Tractor model and the regional-ancestry test (Hispanic-dominated loci), from
# the "windows" run:
#   tasks 0-2: lead-SNP rows of the Tractor dosage and hapcount tables (chr10 PCGF5, chr11 MAP4K2, chr16 ZNF423 / N4BP1)
#              -> leadsnp_extract/chrN.anc{a}.{dosage,hapcount}.lead.txt   (read by tractor_logistic_wald.py)
#   task 3:    RFMix forward-backward posteriors over the locus windows of config/regions_s8.tsv
#              -> windows/rfmix_regions/extracted_full/*.fb.tsv            (read by build_s8_permutation.py, s8_covariate_adjusted.py)
# Usage: LA_RESULTS_DIR=... CODE_DIR=path/to/tractor_association sbatch --array=0-3 extracts.sbatch
#SBATCH --job-name=la_extracts
#SBATCH --output=logs/extracts_%a_%j.out
#SBATCH --error=logs/extracts_%a_%j.err
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
set -euo pipefail
RES=$LA_RESULTS_DIR
OUT=$RES/leadsnp_extract; mkdir -p $OUT
t=$SLURM_ARRAY_TASK_ID
if [ "$t" -le 2 ]; then
  CHRS=(10 11 16)
  c=${CHRS[$t]}
  IN=$RES/windows/tractor
  declare -A POS=( [10]="92862341" [11]="64567692" [16]="48862650 49629206" )   # lead SNP positions (GRCh37)
  pat=$(echo ${POS[$c]} | tr ' ' '|')
  for a in 0 1 2; do for k in dosage hapcount; do
    awk -v p="^($pat)$" 'NR==1 || $2 ~ p' $IN/chr$c.phased.anc$a.$k.txt > $OUT/chr$c.anc$a.$k.lead.txt
    echo "lead chr$c anc$a $k: $(($(wc -l < $OUT/chr$c.anc$a.$k.lead.txt)-1)) rows"
  done; done
elif [ "$t" -eq 3 ]; then
  module load python/3.10.2 2>/dev/null || true
  export PYTHONNOUSERSITE=1
  D=$RES/windows/rfmix_regions; mkdir -p $D/extracted_full
  python3 $CODE_DIR/scripts/01_extract_region.py --fb-dir $RES/windows/rfmix --regions $CODE_DIR/config/regions_s8.tsv --flank 0 --out-dir $D/extracted_full
  ls -la $D/extracted_full
fi
