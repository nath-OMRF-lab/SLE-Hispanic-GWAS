#!/bin/bash
# Submit prepare_inputs, then the ADMIXTURE tasks after it succeeds (config/analysis_hisp_fullyuc_admixture.yml).
# Usage (from the working directory): CODE_DIR=path/to/08_ancestry/global_ancestry bash $CODE_DIR/scripts/submit_all.sh
# Threads per task (one task = one ADMIXTURE run; all tasks run concurrently, so the slowest run sets the finish time):
#   unsupervised K = 2, 3 (tasks 0-19) and supervised K = 3 (tasks 40-49): 16 threads
#   unsupervised K = 4, 5 replicates 2-10 (tasks 21-29, 31-39): 30 threads
#   unsupervised K = 4, 5 replicate 1 with 5-fold CV (tasks 20, 30): 48 threads (longest runs)
set -euo pipefail
cd "${WORK_DIR:-.}"
CODE=${CODE_DIR:-.}
export WORK_DIR=$(pwd) CODE_DIR=$CODE
mkdir -p logs results_hisp_fullyuc_admixture/logs
S=$CODE/scripts
P=$(sbatch --parsable $S/prepare_inputs.sbatch)
A1=$(sbatch --parsable --dependency=afterok:$P --array=0-19 --cpus-per-task=16 $S/run_admixture_array.sbatch)
A2=$(sbatch --parsable --dependency=afterok:$P --array=21-29,31-39 --cpus-per-task=30 $S/run_admixture_array.sbatch)
A3=$(sbatch --parsable --dependency=afterok:$P --array=20,30 --cpus-per-task=48 $S/run_admixture_array.sbatch)
A4=$(sbatch --parsable --dependency=afterok:$P --array=40-49 --cpus-per-task=16 $S/run_admixture_array.sbatch)
echo "prepare=$P K2-3=$A1 K4-5_rep2-10=$A2 K4-5_rep1=$A3 supervised=$A4" | tee -a results_hisp_fullyuc_admixture/logs/submitted.txt
