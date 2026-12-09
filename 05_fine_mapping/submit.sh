#!/usr/bin/env bash
# Submit the SuSiEx fine-mapping pipeline to Slurm via Snakemake's --cluster mode
# (Snakemake 7 syntax). Every rule requests at least 64 GiB memory (see config/analysis.example.yml:
# default_resources.mem_mb) and its own cpus-per-task/time from Snakemake's
# resources block.
#
# Usage:
#   bash submit.sh                       # run everything (rule all)
#   bash submit.sh --dry-run              # preview the DAG
#   bash submit.sh --jobs 10 <target>      # cap concurrent jobs / pick a target
set -euo pipefail

DRY_RUN=""
JOBS=10
TARGETS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run|-n)
            DRY_RUN="--dry-run"
            shift
            ;;
        --jobs|-j)
            JOBS="$2"
            shift 2
            ;;
        *)
            TARGETS+=("$1")
            shift
            ;;
    esac
done

module load python/3.10.2 2>/dev/null || true   # cluster module used for the article run
export PYTHONNOUSERSITE=1

mkdir -p .snakemake logs

snakemake \
    --cluster "sbatch \
        --mem={resources.mem_mb}M \
        --time={resources.time} \
        --cpus-per-task={resources.cores} \
        --job-name=susiex_{rule}_{wildcards} \
        --output=logs/{rule}_{wildcards}_%j.out \
        --error=logs/{rule}_{wildcards}_%j.err" \
    --jobs "$JOBS" \
    --latency-wait 120 \
    --keep-going \
    --rerun-incomplete \
    --configfile config/analysis.example.yml \
    --snakefile Snakefile \
    --printshellcmds \
    $DRY_RUN \
    -- "${TARGETS[@]}"
