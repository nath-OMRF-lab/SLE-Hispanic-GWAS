#!/usr/bin/env bash
# merge_prscsx.sh — Concatenate all 22 per-chromosome PRS-CSx META weight
# files (see scripts/run_prscsx_chrom.sh) into one genome-wide weights
# file, score the target with PLINK, and evaluate against phenotype.
#
# Usage: bash scripts/merge_prscsx.sh \
#            --weights-chrs   "results/.../LAMR_prscsx.chr1.weights.txt,...,chr22..." \
#            --target-prefix  input/individual/LAMR --target-name LAMR \
#            --target-fam     input/individual/LAMR.fam \
#            --trait-type     binary --prevalence "0.001" \
#            --base-names     mex,clm,bentham \
#            --out-dir        results/01c_prscsx/LAMR_prscsx \
#            --label          LAMR_prscsx \
#            --n-boot 1000 --ci-level 0.95 --eval-seed 12345 \
#            --r-module R/4.4.1-mkl --plink-module plink2/1.90b3w \
#            --done-file      results/01c_prscsx/LAMR_prscsx.prscsx.done

set -euo pipefail

WEIGHTS_CHRS=""
POPULATION_WEIGHTS_CHRS=""
TARGET_PREFIX=""; TARGET_NAME=""; TARGET_FAM=""
TRAIT_TYPE="binary"; PREVALENCE=""; BASE_NAMES=""
REPORT_BASE="joint"
OUT_DIR=""; LABEL=""
N_BOOT="1000"; CI_LEVEL="0.95"; EVAL_SEED="12345"
R_MODULE=""; PLINK_MODULE=""; DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --weights-chrs)   WEIGHTS_CHRS="$2";   shift 2 ;;
        --population-weights-chrs) POPULATION_WEIGHTS_CHRS="$2"; shift 2 ;;
        --target-prefix)  TARGET_PREFIX="$2";  shift 2 ;;
        --target-name)    TARGET_NAME="$2";    shift 2 ;;
        --target-fam)     TARGET_FAM="$2";     shift 2 ;;
        --trait-type)     TRAIT_TYPE="$2";     shift 2 ;;
        --prevalence)     PREVALENCE="$2";     shift 2 ;;
        --base-names)     BASE_NAMES="$2";     shift 2 ;;
        --report-base)    REPORT_BASE="$2";    shift 2 ;;
        --out-dir)        OUT_DIR="$2";        shift 2 ;;
        --label)          LABEL="$2";          shift 2 ;;
        --n-boot)         N_BOOT="$2";         shift 2 ;;
        --ci-level)       CI_LEVEL="$2";       shift 2 ;;
        --eval-seed)      EVAL_SEED="$2";      shift 2 ;;
        --r-module)       R_MODULE="$2";       shift 2 ;;
        --plink-module)   PLINK_MODULE="$2";   shift 2 ;;
        --done-file)      DONE_FILE="$2";      shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in WEIGHTS_CHRS POPULATION_WEIGHTS_CHRS TARGET_PREFIX TARGET_NAME TARGET_FAM BASE_NAMES OUT_DIR LABEL DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

mkdir -p "$OUT_DIR"
echo "[merge_prscsx] Loading modules: $R_MODULE, $PLINK_MODULE"
[[ -n "$R_MODULE" ]] && { module load "$R_MODULE" 2>/dev/null || echo "WARNING: module load $R_MODULE failed" >&2; }
[[ -n "$PLINK_MODULE" ]] && { module load "$PLINK_MODULE" 2>/dev/null || echo "WARNING: module load $PLINK_MODULE failed" >&2; }

WEIGHTS_FILE="${OUT_DIR}/${LABEL}.weights.txt"
> "$WEIGHTS_FILE"
IFS=',' read -r -a CHR_FILES <<< "$WEIGHTS_CHRS"
for f in "${CHR_FILES[@]}"; do
    [[ -f "$f" ]] || { echo "ERROR: expected per-chromosome weights file not found: $f" >&2; exit 1; }
    cat "$f" >> "$WEIGHTS_FILE"
done

PROFILE_FILE="${OUT_DIR}/${LABEL}.profile"

# Score every discovery population separately, standardize those scores, and
# learn their linear combination in the supplied validation target.
POP_WEIGHTS_FILE="${OUT_DIR}/${LABEL}.population_weights.tsv"
printf 'BASE\tSNP\tA1\tWEIGHT\n' > "$POP_WEIGHTS_FILE"
IFS=',' read -r -a POP_CHR_FILES <<< "$POPULATION_WEIGHTS_CHRS"
for f in "${POP_CHR_FILES[@]}"; do
    [[ -f "$f" ]] || { echo "ERROR: population weights file not found: $f" >&2; exit 1; }
    tail -n +2 "$f" >> "$POP_WEIGHTS_FILE"
done

IFS=',' read -r -a BASE_ARR <<< "$BASE_NAMES"
PROFILE_ARGS=()
for base in "${BASE_ARR[@]}"; do
    base_weights="${OUT_DIR}/${LABEL}.${base}.weights.txt"
    awk -F'\t' -v b="$base" 'BEGIN{OFS="\t"} NR>1 && $1==b {print $2,$3,$4}' "$POP_WEIGHTS_FILE" > "$base_weights"
    plink --bfile "$TARGET_PREFIX" --score "$base_weights" 1 2 3 sum --out "${OUT_DIR}/${LABEL}.${base}"
    PROFILE_ARGS+=(--profile "${base}=${OUT_DIR}/${LABEL}.${base}.profile")
done

Rscript scripts/fit_prscsx_weights.R \
    "${PROFILE_ARGS[@]}" \
    --fam "$TARGET_FAM" \
    --trait-type "$TRAIT_TYPE" \
    --population-weights "$POP_WEIGHTS_FILE" \
    --out-profile "$PROFILE_FILE" \
    --out-weights "${OUT_DIR}/${LABEL}.stacking_weights.tsv" \
    --out-snp-weights "$WEIGHTS_FILE"

NUM_SNP=$(wc -l < "$WEIGHTS_FILE")
[[ "$NUM_SNP" -gt 0 ]] || { echo "ERROR: validation-weighted PRS-CSx SNP weights are empty for $LABEL" >&2; exit 1; }

SUMMARY_FILE="${OUT_DIR}/${LABEL}.summary"
Rscript scripts/evaluate_prs.R \
    --profile "$PROFILE_FILE" \
    --fam "$TARGET_FAM" \
    --trait-type "$TRAIT_TYPE" \
    --prevalence "$PREVALENCE" \
    --num-snp "$NUM_SNP" \
    --method "prscsx" \
    --base "$REPORT_BASE" \
    --target "$TARGET_NAME" \
    --threshold-label "phi,validation-weighted" \
    --n-boot "$N_BOOT" \
    --ci-level "$CI_LEVEL" \
    --seed "$EVAL_SEED" \
    --out-summary "$SUMMARY_FILE"

TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
mkdir -p "$(dirname "$DONE_FILE")"
cat > "$DONE_FILE" <<EOF
DONE: merge_prscsx for $LABEL
Timestamp: $TIMESTAMP
Combined bases: $BASE_NAMES
Combination: validation-fitted standardized population scores
Stacking weights: ${OUT_DIR}/${LABEL}.stacking_weights.tsv
Num_SNP: $NUM_SNP
Chromosomes merged: ${#CHR_FILES[@]}
Summary: $SUMMARY_FILE
EOF

echo "[merge_prscsx] Completed: $LABEL"
