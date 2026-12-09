#!/usr/bin/env bash
# amr_ldscores_prep.sh — Prepare the external 1000G AMR reference panel
# (resources/refpanel/g1000_amr, n=347) for standard (non-cov) LDSC LD score
# computation, restricted to the ~1.2M HapMap3 SNPs used everywhere else in
# this project:
#   1. Restrict to HM3 SNPs         (plink --extract)  - LD scores are only
#      ever consumed at HM3 sites downstream (rule 03's munge step already
#      restricts every trait's sumstats the same way), so there is no value
#      in scoring the full ~26M-variant panel.
#   2. Fill in cM positions          (plink --cm-map)   - required for
#      --ld-wind-cm in the LD score step; the panel's own .bim ships with a
#      placeholder "0" genetic-distance column.
#   3. Per-chromosome split          (plink --chr c)    - one bfile per
#      autosome, consumed one-per-job by scripts/refpanel_ldscore_chr.sh.
#
# No MAF filter, no relatedness filter, no PCA: unlike the in-sample cov-LDSC
# panel (scripts/covldsc_prep_genotypes.sh), this is an ordinary EXTERNAL
# reference panel of unrelated individuals - the standard LDSC use case.
#
# Usage: bash scripts/amr_ldscores_prep.sh \
#            --bfile              resources/refpanel/g1000_amr \
#            --hm3-snplist        resources/ldscores/euro/w_hm3.snplist \
#            --genetic-map-dir    resources/genetic_map \
#            --plink-module       plink2/1.90b3w \
#            --threads            4 \
#            --out-prefix         resources/ldscores/amr/prep/amr_hm3_cm \
#            --out-chr-dir        resources/ldscores/amr/prep/chr \
#            --done-file          resources/ldscores/amr/prep/prep.done

set -euo pipefail

BFILE=""
HM3_SNPLIST=""
GENETIC_MAP_DIR=""
PLINK_MODULE=""
THREADS="1"
OUT_PREFIX=""
OUT_CHR_DIR=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bfile)              BFILE="$2";              shift 2 ;;
        --hm3-snplist)        HM3_SNPLIST="$2";         shift 2 ;;
        --genetic-map-dir)    GENETIC_MAP_DIR="$2";     shift 2 ;;
        --plink-module)       PLINK_MODULE="$2";        shift 2 ;;
        --threads)            THREADS="$2";             shift 2 ;;
        --out-prefix)         OUT_PREFIX="$2";          shift 2 ;;
        --out-chr-dir)        OUT_CHR_DIR="$2";         shift 2 ;;
        --done-file)          DONE_FILE="$2";           shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BFILE HM3_SNPLIST GENETIC_MAP_DIR PLINK_MODULE OUT_PREFIX OUT_CHR_DIR DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

for ext in bed bim fam; do
    [[ -f "${BFILE}.${ext}" ]] || { echo "ERROR: ${BFILE}.${ext} not found" >&2; exit 1; }
done
[[ -f "$HM3_SNPLIST" ]] || { echo "ERROR: HM3 snplist not found: $HM3_SNPLIST" >&2; exit 1; }
[[ -d "$GENETIC_MAP_DIR" ]] || { echo "ERROR: genetic map dir not found: $GENETIC_MAP_DIR" >&2; exit 1; }

mkdir -p "$(dirname "$OUT_PREFIX")" "$OUT_CHR_DIR"
TMP_DIR="$(dirname "$OUT_PREFIX")/tmp"
mkdir -p "$TMP_DIR"

echo "[amr-ldscores-prep] Loading module: $PLINK_MODULE"
module load "$PLINK_MODULE" 2>/dev/null || \
    echo "WARNING: module load failed — ensure plink (v1.9) is in PATH" >&2

# ------------------------------------------------------------------ #
# 1. Restrict to HM3 SNPs
# ------------------------------------------------------------------ #
echo "[amr-ldscores-prep] Step 1/3: restricting to HM3 SNP list ($HM3_SNPLIST)"
plink --bfile "$BFILE" \
    --extract "$HM3_SNPLIST" \
    --threads "$THREADS" \
    --make-bed \
    --out "${TMP_DIR}/hm3"

# ------------------------------------------------------------------ #
# 2. Fill in cM positions from the 1000G phase1 SHAPEIT2 combined map
# ------------------------------------------------------------------ #
echo "[amr-ldscores-prep] Step 2/3: interpolating genetic (cM) positions"
plink --bfile "${TMP_DIR}/hm3" \
    --cm-map "${GENETIC_MAP_DIR}/genetic_map_chr@_combined_b37.txt" \
    --threads "$THREADS" \
    --make-bed \
    --out "$OUT_PREFIX"

rm -f "${TMP_DIR}/hm3".{bed,bim,fam,log}

# ------------------------------------------------------------------ #
# 3. Per-chromosome split (one bfile per autosome)
# ------------------------------------------------------------------ #
echo "[amr-ldscores-prep] Step 3/3: splitting into per-chromosome bfiles"
for CHR in $(seq 1 22); do
    CHR_OUT_DIR="${OUT_CHR_DIR}/chr${CHR}"
    mkdir -p "$CHR_OUT_DIR"
    plink --bfile "$OUT_PREFIX" \
        --chr "$CHR" \
        --threads "$THREADS" \
        --make-bed \
        --out "${CHR_OUT_DIR}/chr${CHR}"
done

N_SNPS_FINAL=$(wc -l < "${OUT_PREFIX}.bim")
N_INDIV=$(wc -l < "${OUT_PREFIX}.fam")
TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: amr_ldscores_prep
Timestamp: $TIMESTAMP
Input bfile: $BFILE
HM3 snplist: $HM3_SNPLIST
SNPs after HM3 restriction + cM mapping: $N_SNPS_FINAL
Individuals: $N_INDIV
Per-chromosome bfiles: ${OUT_CHR_DIR}/chr{1..22}/chr{1..22}
EOF

echo "[amr-ldscores-prep] Completed: $N_SNPS_FINAL SNPs, $N_INDIV individuals"
