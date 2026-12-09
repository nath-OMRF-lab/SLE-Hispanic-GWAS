#!/usr/bin/env bash
set -euo pipefail

# The four pipeline steps used in the article, in order. Each is submitted via submit.sh (Snakemake with
# --cluster sbatch) inside a login shell so that the cluster's environment modules (python, fizi, plink) are
# available. Run from this folder after creating configs/analysis.yml.

# Step 01: extract the rows of each region from each target's summary statistics.
bash --login -lc './submit.sh --snakefile rules/01_extract_regions.smk --jobs 8 --cores 8 --nolock'

# Step 02: harmonize the per-region rows to the matching reference panel (allele / strand alignment).
bash --login -lc './submit.sh --snakefile rules/02_harmonize_to_ref.smk --jobs 8 --cores 8 --nolock'

# Step 03: FIZI imputation (one SLURM job per target and region).
bash --login -lc './submit.sh --snakefile rules/03_impute_fizi.smk --jobs 22 --nolock'

# Step 05: filter the imputed rows (R2.BLUP, |Z|, palindromic, reference-panel MAF) and add the panel allele
# frequencies. Thresholds in configs/analysis.yml under fizi.filter.
bash --login -lc './submit.sh --snakefile rules/05_filter_fizi.smk --jobs 4 --nolock'
