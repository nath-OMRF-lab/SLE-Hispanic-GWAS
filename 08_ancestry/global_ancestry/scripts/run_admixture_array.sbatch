#!/bin/bash
#SBATCH --job-name=fullyuc_admix
#SBATCH --output=logs/fullyuc_admix_%A_%a.out
#SBATCH --error=logs/fullyuc_admix_%A_%a.err
#SBATCH --mem=24G
#SBATCH --cpus-per-task=30
#SBATCH --time=4-00:00:00
#SBATCH --array=0-49
# ADMIXTURE runs for config/analysis_hisp_fullyuc_admixture.yml. One task per ADMIXTURE run:
#   tasks 0-39  unsupervised, K = 2..5 x replicates 1..10 (all 811 references)
#   tasks 40-49 supervised,   K = 3     x replicates 1..10 (AMR/EUR/AFR references fixed via .pop)
# seed = 42 + replicate; threads = --cpus-per-task given at submission (submit_all.sh); 5-fold cross-validation (--cv=5) on replicate 1 of each K only,
# the other replicates without cross-validation. Standalone array (admixture_regions_run_k fails under Snakemake dispatch).
set -euo pipefail
cd "${WORK_DIR:-.}"
source /etc/profile.d/modules.sh 2>/dev/null || true
module load admixture/1.3.0
OUT=results_hisp_fullyuc_admixture   # = results_dir of the config
i=${SLURM_ARRAY_TASK_ID}
if [ "$i" -lt 40 ]; then
    MODE=unsupervised; K=$(( 2 + i / 10 )); REP=$(( i % 10 + 1 )); IN=$OUT/pruned/admixture_input; SUP=""
else
    MODE=supervised; K=3; REP=$(( i - 39 )); IN=$OUT/supervised_input/supervised_input; SUP="--supervised"
fi
SEED=$(( 42 + REP ))
CV=""
if [ "$REP" -eq 1 ]; then CV="--cv=5"; fi
D=$OUT/admixture_$MODE/K$K/rep$REP
mkdir -p $D
cd $D
rm -f admixture.done cv_error.txt loglik.txt k$K.Q k$K.P data.$K.Q data.$K.P
for e in bed bim fam; do ln -sf ../../../../$IN.$e data.$e; done
if [ -n "$SUP" ]; then cp -f ../../../../$IN.pop data.pop; fi
echo "mode=$MODE K=$K rep=$REP seed=$SEED cv=${CV:-none} threads=${SLURM_CPUS_PER_TASK} start $(date)" > run_info.txt
admixture -s $SEED $CV -j${SLURM_CPUS_PER_TASK} $SUP data.bed $K > admixture.log 2>&1
grep -h "CV error" admixture.log > cv_error.txt || true
{ grep -h "^Loglikelihood:" admixture.log || true; } | tail -1 > loglik.txt
mv data.$K.Q k$K.Q; mv data.$K.P k$K.P
echo "end $(date)" >> run_info.txt
touch admixture.done
