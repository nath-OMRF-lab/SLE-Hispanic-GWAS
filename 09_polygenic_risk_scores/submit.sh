#!/usr/bin/env bash
# submit.sh — SLURM cluster submission wrapper for the PRSice-2 pipeline.
#
# Usage:
#   ./submit.sh                          # Full pipeline
#   ./submit.sh --dry-run                # Dry run (no execution)
#   ./submit.sh results/03_final_report/prs_summary_report.xlsx.done  # Specific target
#   ./submit.sh --jobs 50 --cores 100    # Custom resource limits
#   ./submit.sh --snakefile Snakefile    # Custom snakefile

set -euo pipefail

# ------------------------------------------------------------------ #
# Defaults
# ------------------------------------------------------------------ #
DEFAULT_SNAKEFILE="Snakefile"
DEFAULT_CORES=50
DEFAULT_JOBS=200
DEFAULT_CPUS=4

# ------------------------------------------------------------------ #
# Parse arguments
# ------------------------------------------------------------------ #
DRY_RUN=""
TARGETS=()
SNAKEFILE=""
CORES=""
JOBS=""
EXTRA_FLAGS=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run|-n)
            DRY_RUN="--dry-run"
            shift ;;
        --snakefile)
            SNAKEFILE="$2"
            shift 2 ;;
        --cores)
            CORES="$2"
            shift 2 ;;
        --jobs|-j)
            JOBS="$2"
            shift 2 ;;
        --target)
            TARGETS+=("$2")
            shift 2 ;;
        --*)
            EXTRA_FLAGS="$EXTRA_FLAGS $1"
            if [[ $# -gt 1 && ! "$2" =~ ^-- ]]; then
                EXTRA_FLAGS="$EXTRA_FLAGS $2"
                shift 2
            else
                shift
            fi ;;
        *)
            TARGETS+=("$1")
            shift ;;
    esac
done

EFFECTIVE_SNAKEFILE="${SNAKEFILE:-$DEFAULT_SNAKEFILE}"
EFFECTIVE_CORES="${CORES:-$DEFAULT_CORES}"
EFFECTIVE_JOBS="${JOBS:-$DEFAULT_JOBS}"

# ------------------------------------------------------------------ #
# Create required directories
# ------------------------------------------------------------------ #
mkdir -p logs

# ------------------------------------------------------------------ #
# Clean stale Snakemake metadata (prevents JSON-parse failures on HPC)
# ------------------------------------------------------------------ #
if [[ -d ".snakemake/metadata" ]]; then
    find .snakemake/metadata -type f -name "*.json" -mtime +7 -delete 2>/dev/null || true
fi

# ------------------------------------------------------------------ #
# Print submission info
# ------------------------------------------------------------------ #
echo "========================================"
echo " PRSice-2 Pipeline — SLURM submission"
echo "========================================"
echo "Snakefile:  $EFFECTIVE_SNAKEFILE"
echo "Cores:      $EFFECTIVE_CORES"
echo "Max jobs:   $EFFECTIVE_JOBS"
echo "Dry run:    ${DRY_RUN:-no}"
if [[ ${#TARGETS[@]} -gt 0 ]]; then
    echo "Targets:    ${TARGETS[*]}"
else
    echo "Targets:    all (from rule all)"
fi
echo "========================================"
echo ""

# ------------------------------------------------------------------ #
# Load environment modules
# ------------------------------------------------------------------ #
module load slurm 2>/dev/null || true
module load python/3.10 2>/dev/null || true

export PYTHONPATH="$(pwd)/utils:${PYTHONPATH:-}"

# ------------------------------------------------------------------ #
# Run Snakemake
# ------------------------------------------------------------------ #
python -m snakemake \
    --cluster "sbatch \
        --mem={resources.mem_mb}M \
        --time={resources.time} \
        --job-name={rule}_{wildcards} \
        --cpus-per-task={resources.cores} \
        --output=logs/{rule}_{wildcards}_%j.out \
        --error=logs/{rule}_{wildcards}_%j.err" \
    --jobs           "$EFFECTIVE_JOBS" \
    --latency-wait   120 \
    --keep-going \
    --rerun-incomplete \
    --snakefile      "$EFFECTIVE_SNAKEFILE" \
    --cores          "$EFFECTIVE_CORES" \
    --verbose \
    --printshellcmds \
    --stats          "logs/snakemake_stats.json" \
    $DRY_RUN \
    $EXTRA_FLAGS \
    ${TARGETS[@]+"${TARGETS[@]}"}
