#!/bin/bash
#SBATCH --job-name=coloc_pergene
#SBATCH --array=0-14                 # one task per eQTL dataset (15 in the article)
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --partition=<your_partition>
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Per-gene COLOC (scripts/Colocalization_PerGene_Locus.R) for every config in config/config_*.yaml.
# Run from this folder: mkdir -p logs && sbatch run_coloc_array.sbatch
# Article run: R 4.4.1 (MKL build), Bioconductor 3.19, coloc 5.2.3.
module load R/4.4.1-mkl bioconductor/3.19   # adapt to your cluster
CONFIGS=($(ls config/config_*.yaml | grep -v '\.example\.yaml$' | sort))
CFG=${CONFIGS[$SLURM_ARRAY_TASK_ID]}
DS=$(grep '^OutDir' "$CFG" | sed -E 's#.*/([^/]+)_coloc_results/?".*#\1#')
echo "config: $CFG dataset: $DS"
Rscript scripts/Colocalization_PerGene_Locus.R "$CFG" "results/pergene/${DS}_pergene_coloc.tsv"
