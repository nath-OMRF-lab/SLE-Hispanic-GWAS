#!/usr/bin/env bash
# refpanel_ldscore_chr.sh — Compute STANDARD (external reference panel, no
# --cov PC-adjustment) LD scores for one chromosome using the project's own
# vendored ldsc/ldsc.py. Produces the standard LDSC per-chromosome triplet
# ({chr}.l2.ldscore.gz, {chr}.l2.M, {chr}.l2.M_5_50), single unpartitioned L2
# column (no --annot) - same format as the "*_weights" dirs used elsewhere in
# this project, so the output doubles as both --ref-ld-chr and --w-ld-chr
# (matching the euro/eas panels' *_weights convention, and cov-LDSC's
# self-weighted single-annotation convention).
#
# Usage: bash scripts/refpanel_ldscore_chr.sh \
#            --bfile          resources/ldscores/amr/prep/chr/chr21/chr21 \
#            --ld-wind-cm     1.0 \
#            --ldsc-script    ldsc/ldsc.py \
#            --python-module  python/2.7.17 \
#            --chr            21 \
#            --out-prefix     resources/ldscores/amr/amr_ldscores/21 \
#            --done-file      results/ldscores_amr/21.done

set -euo pipefail

BFILE=""
LD_WIND_CM="1.0"
LDSC_SCRIPT=""
PYTHON_MODULE=""
CHR=""
OUT_PREFIX=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bfile)           BFILE="$2";           shift 2 ;;
        --ld-wind-cm)      LD_WIND_CM="$2";       shift 2 ;;
        --ldsc-script)     LDSC_SCRIPT="$2";      shift 2 ;;
        --python-module)   PYTHON_MODULE="$2";    shift 2 ;;
        --chr)             CHR="$2";              shift 2 ;;
        --out-prefix)      OUT_PREFIX="$2";       shift 2 ;;
        --done-file)       DONE_FILE="$2";        shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BFILE LDSC_SCRIPT PYTHON_MODULE CHR OUT_PREFIX DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

for ext in bed bim fam; do
    [[ -f "${BFILE}.${ext}" ]] || { echo "ERROR: ${BFILE}.${ext} not found" >&2; exit 1; }
done
[[ -f "$LDSC_SCRIPT" ]] || { echo "ERROR: LDSC script not found: $LDSC_SCRIPT" >&2; exit 1; }

mkdir -p "$(dirname "$OUT_PREFIX")" "$(dirname "$DONE_FILE")"

echo "[refpanel-ldscore] Loading module: $PYTHON_MODULE"
module load "$PYTHON_MODULE" 2>/dev/null || \
    echo "WARNING: module load failed — ensure Python 2.7 is in PATH" >&2

echo "[refpanel-ldscore] chr${CHR}: computing standard LD scores (--ld-wind-cm $LD_WIND_CM)"
python "$LDSC_SCRIPT" \
    --bfile      "$BFILE" \
    --l2 \
    --ld-wind-cm "$LD_WIND_CM" \
    --out        "$OUT_PREFIX"

for suffix in l2.ldscore.gz l2.M l2.M_5_50; do
    [[ -s "${OUT_PREFIX}.${suffix}" ]] || { echo "ERROR: expected output missing: ${OUT_PREFIX}.${suffix}" >&2; exit 1; }
done

TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: refpanel_ldscore_chr${CHR}
Timestamp: $TIMESTAMP
Bfile: $BFILE
ld-wind-cm: $LD_WIND_CM
Output: ${OUT_PREFIX}.l2.ldscore.gz
EOF

echo "[refpanel-ldscore] Completed: chr${CHR}"
