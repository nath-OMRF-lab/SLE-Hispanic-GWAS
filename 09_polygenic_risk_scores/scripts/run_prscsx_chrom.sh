#!/usr/bin/env bash
# run_prscsx_chrom.sh — Run PRS-CSx's joint multi-ancestry mode for ONE
# chromosome of one target. PRS-CSx's own README recommends this too
# ("Parallel computation for the 22 autosomes is recommended") — the
# coupling across populations happens WITHIN a chromosome (that's the whole
# point of PRS-CSx), not ACROSS chromosomes, so splitting by chromosome
# changes nothing about the result. scripts/merge_prscsx.sh concatenates
# every chromosome's meta-analyzed output afterward (see
# rules/01c_run_prscsx.smk).
#
# Usage: bash scripts/run_prscsx_chrom.sh \
#            --base-names      mex,clm,bentham --base-ancestries AMR,AMR,EUR \
#            --base-std-files  path1.tsv,path2.tsv,path3.tsv \
#            --target-prefix   input/individual/TARGET \
#            --prscsx-py       software/PRScsx/PRScsx.py --python-bin python3 \
#            --ref-dir         refpanels/prscs_ld \
#            --out-dir         results/01c_prscsx/TARGET_prscsx \
#            --label           TARGET_prscsx --chrom 1 \
#            --phi "" --thin 5 --seed 12345 --threads 4 \
#            --out-weights     results/01c_prscsx/TARGET_prscsx/TARGET_prscsx.chr1.weights.txt

set -euo pipefail

BASE_NAMES=""; BASE_ANCESTRIES=""; BASE_STD_FILES=""
TARGET_PREFIX=""
PRSCSX_PY=""; PYTHON_BIN="python3"; REF_DIR=""
OUT_DIR=""; LABEL=""; CHROM=""
PHI=""; N_ITER=""; N_BURNIN=""; THIN="5"; SEED="12345"; THREADS="4"
OUT_WEIGHTS=""
OUT_POPULATION_WEIGHTS=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --base-names)      BASE_NAMES="$2";      shift 2 ;;
        --base-ancestries) BASE_ANCESTRIES="$2"; shift 2 ;;
        --base-std-files)  BASE_STD_FILES="$2";  shift 2 ;;
        --target-prefix)   TARGET_PREFIX="$2";   shift 2 ;;
        --prscsx-py)       PRSCSX_PY="$2";       shift 2 ;;
        --python-bin)      PYTHON_BIN="$2";      shift 2 ;;
        --ref-dir)         REF_DIR="$2";         shift 2 ;;
        --out-dir)         OUT_DIR="$2";         shift 2 ;;
        --label)           LABEL="$2";           shift 2 ;;
        --chrom)           CHROM="$2";           shift 2 ;;
        --phi)             PHI="$2";             shift 2 ;;
        --n-iter)          N_ITER="$2";          shift 2 ;;
        --n-burnin)        N_BURNIN="$2";        shift 2 ;;
        --thin)            THIN="$2";            shift 2 ;;
        --seed)            SEED="$2";            shift 2 ;;
        --threads)         THREADS="$2";         shift 2 ;;
        --out-weights)     OUT_WEIGHTS="$2";     shift 2 ;;
        --out-population-weights) OUT_POPULATION_WEIGHTS="$2"; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BASE_NAMES BASE_ANCESTRIES BASE_STD_FILES TARGET_PREFIX PRSCSX_PY REF_DIR OUT_DIR LABEL CHROM OUT_WEIGHTS OUT_POPULATION_WEIGHTS; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

[[ -f "${TARGET_PREFIX}.bim" ]] || { echo "ERROR: target .bim not found: ${TARGET_PREFIX}.bim" >&2; exit 1; }
[[ -f "$PRSCSX_PY" ]]           || { echo "ERROR: PRScsx.py not found: $PRSCSX_PY" >&2; exit 1; }
[[ -d "$REF_DIR" ]]             || { echo "ERROR: PRS-CSx LD reference dir not found: $REF_DIR" >&2; exit 1; }

mkdir -p "$OUT_DIR"

export MKL_NUM_THREADS="$THREADS"
export NUMEXPR_NUM_THREADS="$THREADS"
export OMP_NUM_THREADS="$THREADS"

IFS=',' read -r -a NAMES_ARR <<< "$BASE_NAMES"
IFS=',' read -r -a ANC_ARR   <<< "$BASE_ANCESTRIES"
IFS=',' read -r -a STD_ARR   <<< "$BASE_STD_FILES"
N_POPS=${#NAMES_ARR[@]}
[[ "$N_POPS" -ge 2 ]] || { echo "ERROR: PRS-CSx joint mode needs >=2 bases, got $N_POPS" >&2; exit 1; }
# PRS-CSx names population posterior files by ancestry, so duplicate labels
# would overwrite one another and cannot support population-score stacking.
if [[ "$(printf '%s\n' "${ANC_ARR[@]}" | sort -u | wc -l)" -ne "$N_POPS" ]]; then
    echo "ERROR: validation-weighted PRS-CSx groups require one input per ancestry" >&2
    exit 1
fi

SST_FILES=()
N_GWAS_VALS=()
for i in "${!NAMES_ARR[@]}"; do
    [[ -f "${STD_ARR[$i]}" ]] || { echo "ERROR: standardized base file not found: ${STD_ARR[$i]}" >&2; exit 1; }
    # Chromosome-specific filename: multiple chr jobs run concurrently
    # against the same OUT_DIR, must not collide on the same sst path.
    SST="${OUT_DIR}/${LABEL}.${NAMES_ARR[$i]}.chr${CHROM}.prscsx_sumstats.txt"
    awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print "SNP","A1","A2","BETA","SE"; next} {print $1,$4,$5,$6,$7}' "${STD_ARR[$i]}" > "$SST"
    SST_FILES+=("$SST")
    N=$(awk -F'\t' 'NR>1 && $9 != "" {s+=$9; c++} END{if (c>0) printf "%d", s/c; else print 0}' "${STD_ARR[$i]}")
    [[ "$N" -gt 0 ]] || { echo "ERROR: could not determine GWAS N from ${STD_ARR[$i]}" >&2; exit 1; }
    N_GWAS_VALS+=("$N")
done

SST_JOINED=$(IFS=,; echo "${SST_FILES[*]}")
NGWAS_JOINED=$(IFS=,; echo "${N_GWAS_VALS[*]}")
POP_JOINED=$(IFS=,; echo "${ANC_ARR[*]}")

PHI_FLAG=""
[[ -n "$PHI" ]] && PHI_FLAG="--phi=$PHI"

MCMC_FLAGS=""
[[ -n "$N_ITER" && -n "$N_BURNIN" ]] && MCMC_FLAGS="--n_iter=$N_ITER --n_burnin=$N_BURNIN"

echo "[prscsx_chrom] $LABEL chr$CHROM: ${NAMES_ARR[*]} (pops: ${ANC_ARR[*]})"
"$PYTHON_BIN" "$PRSCSX_PY" \
    --ref_dir="$REF_DIR" \
    --bim_prefix="$TARGET_PREFIX" \
    --sst_file="$SST_JOINED" \
    --n_gwas="$NGWAS_JOINED" \
    --pop="$POP_JOINED" \
    --chrom="$CHROM" \
    $MCMC_FLAGS \
    --meta=True \
    --thin="$THIN" --seed="$SEED" \
    $PHI_FLAG \
    --out_dir="$OUT_DIR" \
    --out_name="$LABEL"

printf 'BASE\tSNP\tA1\tWEIGHT\n' > "$OUT_POPULATION_WEIGHTS"
for i in "${!NAMES_ARR[@]}"; do
    matched=0
    for f in "${OUT_DIR}/${LABEL}_${ANC_ARR[$i]}"_pst_eff_a1_b*_chr${CHROM}.txt; do
        [[ -f "$f" ]] || continue
        awk -v base="${NAMES_ARR[$i]}" 'BEGIN{OFS="\t"} {print base,$2,$4,$6}' "$f" >> "$OUT_POPULATION_WEIGHTS"
        matched=1
        break
    done
    [[ "$matched" -eq 1 ]] || { echo "ERROR: no population posterior file for ${NAMES_ARR[$i]} (${ANC_ARR[$i]}) chr$CHROM" >&2; exit 1; }
done

MATCHED=0
for f in "${OUT_DIR}/${LABEL}"_META_pst_eff_a1_b*_chr${CHROM}.txt; do
    [[ -f "$f" ]] || continue
    awk -F'\t' 'BEGIN{OFS="\t"} {print $2,$4,$6}' "$f" > "$OUT_WEIGHTS"
    MATCHED=1
    break
done
if [[ "$MATCHED" -ne 1 ]]; then
    echo "ERROR: no PRS-CSx META posterior effect file found for chr$CHROM matching ${OUT_DIR}/${LABEL}_META_pst_eff_a1_b*_chr${CHROM}.txt" >&2
    exit 1
fi

echo "[prscsx_chrom] $LABEL chr$CHROM done: $(wc -l < "$OUT_WEIGHTS") SNPs -> $OUT_WEIGHTS"
