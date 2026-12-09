#!/usr/bin/env bash
# run_prsice.sh — Run PRSice-2 for one (target, base) pair.
#
# Invokes PRSice.R (not the compiled binary directly) so that PRSice's own
# native plots (bar plot, high-resolution p-value-threshold plot, and — if
# --quantile is set — the quantile strata plot) are generated; the R wrapper
# is what does the plotting after the PRSice_linux binary computes clumping
# and per-threshold scores.
#
# Also runs scripts/evaluate_prs.R against PRSice's own .best file at the
# end (see the "Sanity-check expected outputs" section below) — PRSice's
# native .summary has a point-estimate R2 only, so this adds AUC+CI/R2-CI
# in the same schema PRS-CS/PRS-CSx/LDpred2 use, for Step 02/03.
#
# --print-snp makes PRSice also write a <label>.snp file (every SNP that
# survived clumping, across all thresholds) — scripts/extract_prsice_snp_weights.R
# combines that with the best-fit p-value threshold (from .summary) and the
# base's own effect sizes to recover exactly which SNPs (and what weight)
# went into the best-fit PRS, for the per-SNP weight report (rules/04_snp_weights.smk).
#
# Usage: bash scripts/run_prsice.sh \
#            --base-file      results/00_validate_base/BASE.standardized.tsv \
#            --base-name      BASE \
#            --target-prefix  input/individual/TARGET --target-name TARGET \
#            --ld-prefix      refpanels/plink_by_superpop/1kg_phase3_hg19.AMR \
#            --out-dir        results/01_prsice/TARGET_vs_BASE \
#            --label          TARGET_vs_BASE \
#            --trait-type     binary \
#            --prsice-r       prsice/PRSice.R \
#            --prsice-bin     prsice/PRSice_linux \
#            --r-module       R/4.4.1-mkl \
#            --clump-kb       250 --clump-r2 0.1 --clump-p 1 \
#            --bar-levels     "5e-08,1e-06,...,1" \
#            --fastscore      false \
#            --lower 5e-08 --upper 0.5 --interval 5e-05 \
#            --perm 0 \
#            --keep-ambig     false \
#            --prevalence     "" \
#            --threads        4 \
#            --extra-flags    "" \
#            --extract-file   results/00c_refpanel/AMR.extract.snplist \
#            --n-boot 1000 --ci-level 0.95 --eval-seed 12345 \
#            --done-file      results/01_prsice/TARGET_vs_BASE.prsice.done

set -euo pipefail

BASE_FILE=""; TARGET_PREFIX=""; LD_PREFIX=""; OUT_DIR=""; LABEL=""
BASE_NAME=""; TARGET_NAME=""
TRAIT_TYPE="binary"; PRSICE_R=""; PRSICE_BIN=""; R_MODULE=""
CLUMP_KB="250"; CLUMP_R2="0.1"; CLUMP_P="1"
BAR_LEVELS=""; FASTSCORE="false"
LOWER="5e-08"; UPPER="0.5"; INTERVAL="5e-05"
PERM="0"; KEEP_AMBIG="false"; PREVALENCE=""
THREADS="4"; EXTRA_FLAGS=""; DONE_FILE=""; EXTRACT_FILE=""; EVAL_FAM=""
N_BOOT="1000"; CI_LEVEL="0.95"; EVAL_SEED="12345"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --base-file)      BASE_FILE="$2";      shift 2 ;;
        --base-name)      BASE_NAME="$2";      shift 2 ;;
        --target-prefix)  TARGET_PREFIX="$2";  shift 2 ;;
        --target-name)    TARGET_NAME="$2";    shift 2 ;;
        --ld-prefix)      LD_PREFIX="$2";      shift 2 ;;
        --out-dir)        OUT_DIR="$2";        shift 2 ;;
        --label)          LABEL="$2";          shift 2 ;;
        --trait-type)     TRAIT_TYPE="$2";     shift 2 ;;
        --prsice-r)       PRSICE_R="$2";       shift 2 ;;
        --prsice-bin)     PRSICE_BIN="$2";     shift 2 ;;
        --r-module)       R_MODULE="$2";       shift 2 ;;
        --clump-kb)       CLUMP_KB="$2";       shift 2 ;;
        --clump-r2)       CLUMP_R2="$2";       shift 2 ;;
        --clump-p)        CLUMP_P="$2";        shift 2 ;;
        --bar-levels)     BAR_LEVELS="$2";     shift 2 ;;
        --fastscore)      FASTSCORE="$2";      shift 2 ;;
        --lower)          LOWER="$2";          shift 2 ;;
        --upper)          UPPER="$2";          shift 2 ;;
        --interval)       INTERVAL="$2";       shift 2 ;;
        --perm)           PERM="$2";           shift 2 ;;
        --keep-ambig)     KEEP_AMBIG="$2";     shift 2 ;;
        --prevalence)     PREVALENCE="$2";     shift 2 ;;
        --threads)        THREADS="$2";        shift 2 ;;
        --extra-flags)    EXTRA_FLAGS="$2";    shift 2 ;;
        --eval-fam)       EVAL_FAM="$2";       shift 2 ;;
        --extract-file)   EXTRACT_FILE="$2";   shift 2 ;;
        --n-boot)         N_BOOT="$2";         shift 2 ;;
        --ci-level)       CI_LEVEL="$2";       shift 2 ;;
        --eval-seed)      EVAL_SEED="$2";      shift 2 ;;
        --done-file)      DONE_FILE="$2";      shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BASE_FILE BASE_NAME TARGET_PREFIX TARGET_NAME OUT_DIR LABEL PRSICE_R PRSICE_BIN R_MODULE DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

[[ -f "$BASE_FILE" ]]              || { echo "ERROR: base file not found: $BASE_FILE" >&2; exit 1; }
[[ -f "${TARGET_PREFIX}.bed" ]]    || { echo "ERROR: target .bed not found: ${TARGET_PREFIX}.bed" >&2; exit 1; }
[[ -f "$PRSICE_R" ]]               || { echo "ERROR: PRSice.R not found: $PRSICE_R" >&2; exit 1; }
[[ -x "$PRSICE_BIN" ]]             || { echo "ERROR: PRSice binary not found/executable: $PRSICE_BIN" >&2; exit 1; }

# Resolve to absolute paths BEFORE we cd into OUT_DIR below.
BASE_FILE=$(readlink -f "$BASE_FILE")
TARGET_PREFIX=$(readlink -f "$TARGET_PREFIX" 2>/dev/null || echo "$TARGET_PREFIX")
[[ -n "$LD_PREFIX" ]] && LD_PREFIX=$(readlink -f "$LD_PREFIX" 2>/dev/null || echo "$LD_PREFIX")
PRSICE_R=$(readlink -f "$PRSICE_R")
PRSICE_BIN=$(readlink -f "$PRSICE_BIN")
[[ -n "$EXTRACT_FILE" ]] && EXTRACT_FILE=$(readlink -f "$EXTRACT_FILE")

mkdir -p "$OUT_DIR"

echo "[prsice] Loading module: $R_MODULE"
module load "$R_MODULE" 2>/dev/null || echo "WARNING: module load failed — ensure Rscript in PATH" >&2

BINARY_TARGET="F"
[[ "$TRAIT_TYPE" == "binary" ]] && BINARY_TARGET="T"

AMBIG_FLAG=""
[[ "$KEEP_AMBIG" == "true" ]] && AMBIG_FLAG="--keep-ambig"

FASTSCORE_FLAG=""
[[ "$FASTSCORE" == "true" ]] && FASTSCORE_FLAG="--fastscore"

PERM_FLAGS=""
[[ "$PERM" != "0" && -n "$PERM" ]] && PERM_FLAGS="--perm $PERM"

LD_FLAGS=""
[[ -n "$LD_PREFIX" ]] && LD_FLAGS="--ld $LD_PREFIX"

EXTRACT_FLAGS=""
[[ -n "$EXTRACT_FILE" ]] && EXTRACT_FLAGS="--extract $EXTRACT_FILE"

# Optional sample restriction (e.g. the GWAS-QC'd individuals): PRSice --keep, and the evaluation below
KEEP_FLAGS=""
[[ -n "$EVAL_FAM" ]] && { EVAL_FAM=$(readlink -f "$EVAL_FAM"); KEEP_FLAGS="--keep $EVAL_FAM"; }

PREV_FLAGS=""
[[ -n "$PREVALENCE" && "$BINARY_TARGET" == "T" ]] && PREV_FLAGS="--prevalence $PREVALENCE"

echo "[prsice] Running PRSice-2 for $LABEL (trait_type=$TRAIT_TYPE, threads=$THREADS)"

# Run inside OUT_DIR so all PRSice outputs (.summary/.prsice/.best/.log/plots)
# land there with a clean relative --out prefix.
(
    cd "$OUT_DIR"
    Rscript "$PRSICE_R" \
        --prsice "$PRSICE_BIN" \
        --base "$BASE_FILE" \
        --snp SNP --chr CHR --bp POS --A1 A1 --A2 A2 \
        --stat BETA --beta --pvalue P \
        --target "$TARGET_PREFIX" \
        --binary-target "$BINARY_TARGET" \
        $LD_FLAGS \
        $EXTRACT_FLAGS \
        $KEEP_FLAGS \
        --clump-kb "$CLUMP_KB" --clump-r2 "$CLUMP_R2" --clump-p "$CLUMP_P" \
        --bar-levels "$BAR_LEVELS" \
        $FASTSCORE_FLAG \
        --lower "$LOWER" --upper "$UPPER" --interval "$INTERVAL" \
        --quantile 10 --quant-ref 1 \
        $PERM_FLAGS \
        $AMBIG_FLAG \
        $PREV_FLAGS \
        --thread "$THREADS" \
        --seed 12345 \
        --out "$LABEL" \
        --print-snp \
        $EXTRA_FLAGS
)

# ------------------------------------------------------------------ #
# Sanity-check expected outputs, then write the .done marker
# ------------------------------------------------------------------ #
SUMMARY_FILE="${OUT_DIR}/${LABEL}.summary"
PRSICE_FILE="${OUT_DIR}/${LABEL}.prsice"
BEST_FILE="${OUT_DIR}/${LABEL}.best"
SNP_FILE="${OUT_DIR}/${LABEL}.snp"

for f in "$SUMMARY_FILE" "$PRSICE_FILE" "$BEST_FILE" "$SNP_FILE"; do
    [[ -f "$f" ]] || { echo "ERROR: expected PRSice output not found: $f" >&2; exit 1; }
done

# ------------------------------------------------------------------ #
# PRSice's own .summary has a point-estimate PRS.R2 only — no AUC, no CI.
# Run the same evaluate_prs.R pass the other three methods go through,
# against PRSice's own .best file (best-fit-threshold per-individual PRS),
# so every method ends up with AUC+CI/R2-CI in a matching schema for
# Step 02/03 — see bioconfigme.get_target_summary_manifest.
# ------------------------------------------------------------------ #
NUM_SNP=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if ($i=="Num_SNP") c=i} NR==2{print $c; exit}' "$SUMMARY_FILE")
[[ -n "$NUM_SNP" ]] || { echo "ERROR: could not find Num_SNP in $SUMMARY_FILE" >&2; exit 1; }

EVAL_SUMMARY_FILE="${OUT_DIR}/${LABEL}.evaluated.summary"
Rscript scripts/evaluate_prs.R \
    --profile "$BEST_FILE" \
    --fam "${EVAL_FAM:-${TARGET_PREFIX}.fam}" \
    --trait-type "$TRAIT_TYPE" \
    --prevalence "$PREVALENCE" \
    --num-snp "$NUM_SNP" \
    --method "prsice" \
    --base "$BASE_NAME" \
    --target "$TARGET_NAME" \
    --threshold-label "best" \
    --n-boot "$N_BOOT" \
    --ci-level "$CI_LEVEL" \
    --seed "$EVAL_SEED" \
    --out-summary "$EVAL_SUMMARY_FILE"

TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
mkdir -p "$(dirname "$DONE_FILE")"
cat > "$DONE_FILE" <<EOF
DONE: run_prsice for $LABEL
Timestamp: $TIMESTAMP
Summary: $SUMMARY_FILE
Prsice: $PRSICE_FILE
Best: $BEST_FILE
Evaluated: $EVAL_SUMMARY_FILE
EOF

echo "[prsice] Completed: $LABEL"
