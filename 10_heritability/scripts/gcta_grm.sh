#!/usr/bin/env bash
# gcta_grm.sh — Build a GCTA genetic relationship matrix (GRM) from an
# in-sample cohort genotype panel, restricted to the project's standard
# ~1.2M HapMap3 SNP list first.
#
# Two steps:
#   1. plink --extract  - restrict the already MAF-filtered/relatedness-
#      filtered in-sample panel (rule 11's cov-LDSC prep output, reused
#      unchanged) to the HM3 SNP list. GCTA's GRM step is O(N^2*M) in both
#      time and memory - the full ~5.6-5.9M-SNP panel OOM-killed during
#      testing; HapMap3-scale SNP counts are the standard practice for
#      GREML (also matches the SNP-set scale of LDSC/Popcorn elsewhere in
#      this project, keeping the comparison apples-to-apples).
#   2. gcta --make-grm  - compute the GRM from the HM3-restricted panel.
#
# Usage: bash scripts/gcta_grm.sh \
#            --bfile           results/11_covldsc/genotypes/clm_covldsc_maf_cm \
#            --hm3-snplist     resources/ldscores/amr/w_hm3.snplist \
#            --plink-module    plink2/1.90b3w \
#            --gcta-module     gcta/1.26.0 \
#            --threads         8 \
#            --out-prefix      results/13_gcta/grm/clm \
#            --done-file       results/13_gcta/grm/clm.grm.done

set -euo pipefail

BFILE=""
HM3_SNPLIST=""
PLINK_MODULE=""
GCTA_MODULE=""
THREADS="1"
OUT_PREFIX=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bfile)         BFILE="$2";         shift 2 ;;
        --hm3-snplist)   HM3_SNPLIST="$2";   shift 2 ;;
        --plink-module)  PLINK_MODULE="$2";  shift 2 ;;
        --gcta-module)   GCTA_MODULE="$2";   shift 2 ;;
        --threads)       THREADS="$2";       shift 2 ;;
        --out-prefix)    OUT_PREFIX="$2";    shift 2 ;;
        --done-file)     DONE_FILE="$2";     shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BFILE HM3_SNPLIST PLINK_MODULE GCTA_MODULE OUT_PREFIX DONE_FILE; do
    [[ -n "${!var}" ]] || { echo "ERROR: --${var//_/-} is required" >&2; exit 1; }
done
for ext in bed bim fam; do
    [[ -f "${BFILE}.${ext}" ]] || { echo "ERROR: ${BFILE}.${ext} not found" >&2; exit 1; }
done
[[ -f "$HM3_SNPLIST" ]] || { echo "ERROR: HM3 snplist not found: $HM3_SNPLIST" >&2; exit 1; }

mkdir -p "$(dirname "$OUT_PREFIX")"
TMP_DIR="$(dirname "$OUT_PREFIX")/tmp_$(basename "$OUT_PREFIX")"
mkdir -p "$TMP_DIR"

echo "[gcta-grm] Loading modules: $PLINK_MODULE, $GCTA_MODULE"
module load "$PLINK_MODULE" 2>/dev/null || echo "WARNING: plink module load failed" >&2

echo "[gcta-grm] Step 1/2: restricting to HM3 SNP list"
tail -n +2 "$HM3_SNPLIST" | cut -f1 > "${TMP_DIR}/hm3.snps"
plink --bfile "$BFILE" \
    --extract "${TMP_DIR}/hm3.snps" \
    --make-bed \
    --out "${TMP_DIR}/hm3_restricted" \
    --threads "$THREADS"

module load "$GCTA_MODULE" 2>/dev/null || echo "WARNING: gcta module load failed" >&2

# See scripts/gcta_reml_h2.sh for why this is set (Intel MKL crashes with
# "Illegal instruction" on this cluster's AMD EPYC nodes) - applied here too
# as a defensive measure, even though --make-grm did not reproduce the
# crash in testing. Harmless (no-op) on Intel nodes.
export MKL_DEBUG_CPU_TYPE=5

echo "[gcta-grm] Step 2/2: computing GRM"
gcta --bfile "${TMP_DIR}/hm3_restricted" \
    --autosome \
    --make-grm \
    --out "$OUT_PREFIX" \
    --thread-num "$THREADS"

[[ -f "${OUT_PREFIX}.grm.bin" ]] || { echo "ERROR: GRM not produced: ${OUT_PREFIX}.grm.bin" >&2; exit 1; }

N_SNPS=$(wc -l < "${TMP_DIR}/hm3_restricted.bim")
N_INDIV=$(wc -l < "${TMP_DIR}/hm3_restricted.fam")

rm -rf "$TMP_DIR"

TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: gcta_grm
Timestamp: $TIMESTAMP
Input bfile: $BFILE
HM3 snplist: $HM3_SNPLIST
GRM prefix: $OUT_PREFIX
SNPs used: $N_SNPS
Individuals: $N_INDIV
EOF
echo "[gcta-grm] Completed: $OUT_PREFIX ($N_SNPS SNPs, $N_INDIV individuals)"
