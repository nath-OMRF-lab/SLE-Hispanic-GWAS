#!/usr/bin/env bash
# Sequential RFMix local-ancestry stages for one work directory (one RFMix run = one configs/analysis.yml).
# The article used four work directories with the same code and settings, differing only in results_dir and
# data.loci_file (see README.md): windows, wc6, wc1116, rest110.
# Usage (from inside the work directory, which holds rules/ scripts/ utils/ configs/ submit.sh):
#   bash run_stages.sh <first_stage> <last_stage> <jobs> [highmem_from_stage] [--dry-run]
# Stages:
#   1 build_reference_sample_lists            (rules/example_complete.smk)
#   2 subset_reference_panel_done             (rules/subset_reference_panel.smk)
#   3 prepare_cohort_regions_from_plink_done  (rules/prepare_cohort_regions_from_plink.smk)
#   4 harmonize_cohort_alleles_done           (rules/harmonize_cohort_alleles.smk)
#   5 phase_cohort_for_rfmix_done             (rules/phase_cohort_for_rfmix.smk; SHAPEIT5)
#   6 run_rfmix_done                          (rules/run_rfmix.smk; RFMix v2)
#   7 extract_tracts_done                     (rules/extract_tracts.smk; Tractor extract_tracts)
# (The original runs also executed merge_rfmix_outputs and rfmix_posterior_diagnostic between stages 6 and 7; their
#  outputs - merged Q/msp tables and a posterior diagnostic - are not used by any article analysis and are left out.)
set -euo pipefail
FIRST=$1; LAST=$2; JOBS=$3; HIGHMEM_FROM=${4:-99}; DRY=${5:-}
module load slurm 2>/dev/null || true

SNAKE=(rules/example_complete.smk rules/subset_reference_panel.smk rules/prepare_cohort_regions_from_plink.smk rules/harmonize_cohort_alleles.smk rules/phase_cohort_for_rfmix.smk rules/run_rfmix.smk rules/extract_tracts.smk)
TARGET=(build_reference_sample_lists subset_reference_panel_done prepare_cohort_regions_from_plink_done harmonize_cohort_alleles_done phase_cohort_for_rfmix_done run_rfmix_done extract_tracts_done)

for ((s=FIRST; s<=LAST; s++)); do
  i=$((s-1))
  HM=""
  if [ "$s" -ge "$HIGHMEM_FROM" ]; then HM="--prefer-highmem"; fi
  echo "=== [$(date)] STAGE $s: ${TARGET[$i]} (${SNAKE[$i]}) $HM $DRY ==="
  bash submit.sh $HM --snakefile "${SNAKE[$i]}" "${TARGET[$i]}" --jobs "$JOBS" $DRY
  echo "=== [$(date)] STAGE $s DONE ==="
done
echo "=== [$(date)] stages $FIRST-$LAST COMPLETE ==="
