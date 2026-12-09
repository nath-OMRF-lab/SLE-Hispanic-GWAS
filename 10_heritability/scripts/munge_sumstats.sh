#!/usr/bin/env bash
# munge_sumstats.sh — Wrapper for ldsc/munge_sumstats.py (Python 2.7 required).
#
# Usage: bash scripts/munge_sumstats.sh \
#            --gwas-file      results/01_harmonized/TRAIT.tsv \
#            --snplist-file   resources/w_hm3.snplist \
#            --output-prefix  results/03_munged/TRAIT \
#            --sample-size    50000 \
#            --munge-script   ldsc/munge_sumstats.py \
#            --python-module  python/2.7.18 \
#            --done-file      results/03_munged/TRAIT.munge.done

set -euo pipefail

# ------------------------------------------------------------------ #
# Parse arguments
# ------------------------------------------------------------------ #
GWAS_FILE=""
SNPLIST_FILE=""
OUTPUT_PREFIX=""
SAMPLE_SIZE=""
MUNGE_SCRIPT=""
PYTHON_MODULE=""
DONE_FILE=""
CHISQ_MAX="80"        # chi^2 = (BETA/SE)^2 outlier cutoff, applied by us (ldsc/munge_sumstats.py has no --chisq-max)
HLA_CHR="6"           # extended MHC/HLA region to drop (GRCh37/hg19)
HLA_START="25000000"
HLA_END="34000000"
MAF_MIN="0.05"      # conservative MAF floor for LDSC

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gwas-file)      GWAS_FILE="$2";      shift 2 ;;
        --snplist-file)   SNPLIST_FILE="$2";   shift 2 ;;
        --output-prefix)  OUTPUT_PREFIX="$2";  shift 2 ;;
        --sample-size)    SAMPLE_SIZE="$2";    shift 2 ;;
        --munge-script)   MUNGE_SCRIPT="$2";   shift 2 ;;
        --python-module)  PYTHON_MODULE="$2";  shift 2 ;;
        --done-file)      DONE_FILE="$2";      shift 2 ;;
        --chisq-max)      CHISQ_MAX="$2";      shift 2 ;;
        --hla-chr)        HLA_CHR="$2";        shift 2 ;;
        --hla-start)      HLA_START="$2";      shift 2 ;;
        --hla-end)        HLA_END="$2";        shift 2 ;;
        --maf-min)        MAF_MIN="$2";        shift 2 ;;  # BUG FIX: was missing
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

# ------------------------------------------------------------------ #
# Validate required arguments
# ------------------------------------------------------------------ #
for var in GWAS_FILE SNPLIST_FILE OUTPUT_PREFIX SAMPLE_SIZE MUNGE_SCRIPT PYTHON_MODULE DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2
        exit 1
    fi
done

if [[ ! -f "$GWAS_FILE" ]]; then
    echo "ERROR: GWAS file not found: $GWAS_FILE" >&2
    exit 1
fi
if [[ ! -f "$SNPLIST_FILE" ]]; then
    echo "ERROR: SNP list file not found: $SNPLIST_FILE" >&2
    exit 1
fi
if [[ ! -f "$MUNGE_SCRIPT" ]]; then
    echo "ERROR: Munge script not found: $MUNGE_SCRIPT" >&2
    exit 1
fi

# ------------------------------------------------------------------ #
# Create output directory
# ------------------------------------------------------------------ #
mkdir -p "$(dirname "$OUTPUT_PREFIX")"

# ------------------------------------------------------------------ #
# Pre-filter: drop HLA/MHC region (chr6:25-34Mb by default) and
# chi^2 = (BETA/SE)^2 outliers. ldsc/munge_sumstats.py has no --chisq-max
# flag, so this is done ourselves before handing off to LDSC. Run this
# with python3 BEFORE loading the python/2.7 module below — that module's
# environment changes break python3's pandas/numpy imports.
# ------------------------------------------------------------------ #
FILTERED_FILE="${OUTPUT_PREFIX}.prefilter.tsv"
echo "[munge] Pre-filtering HLA region (chr${HLA_CHR}:${HLA_START}-${HLA_END}) and chi^2 > ${CHISQ_MAX}"
python3 - "$GWAS_FILE" "$FILTERED_FILE" "$HLA_CHR" "$HLA_START" "$HLA_END" "$CHISQ_MAX" <<'PY'
import sys
import pandas as pd

gwas_file, out_file, hla_chr, hla_start, hla_end, chisq_max = sys.argv[1:7]
hla_start, hla_end, chisq_max = int(hla_start), int(hla_end), float(chisq_max)

df = pd.read_csv(gwas_file, sep="\t", low_memory=False)
n_input = len(df)

chr_str = df["CHR"].astype(str).str.replace("chr", "", case=False, regex=False)
hla_mask = (chr_str == str(hla_chr)) & df["POS"].between(hla_start, hla_end)
n_hla = int(hla_mask.sum())
df = df[~hla_mask]

chisq = (df["BETA"] / df["SE"]) ** 2
chisq_mask = chisq > chisq_max
n_chisq = int(chisq_mask.sum())
df = df[~chisq_mask]

df.to_csv(out_file, sep="\t", index=False)
print(f"[munge] Pre-filter: {n_input:,} -> {len(df):,} SNPs "
      f"(HLA removed: {n_hla:,}, chi^2>{chisq_max:g} removed: {n_chisq:,})")
PY

# ------------------------------------------------------------------ #
# Load Python 2.7 module
# ------------------------------------------------------------------ #
echo "[munge] Loading Python module: $PYTHON_MODULE"
module load "$PYTHON_MODULE" 2>/dev/null || {
    echo "WARNING: 'module load $PYTHON_MODULE' failed — ensure Python 2.7 is available" >&2
}

python_version=$(python --version 2>&1 || true)
echo "[munge] Python version: $python_version"

# Prefer an explicit Python 2 interpreter for LDSC munge script.
PYTHON_BIN="python"
if ! python - <<'PY' >/dev/null 2>&1
import sys
sys.exit(0 if sys.version_info[0] == 2 else 1)
PY
then
    if command -v python2 >/dev/null 2>&1; then
        PYTHON_BIN="python2"
    elif command -v python2.7 >/dev/null 2>&1; then
        PYTHON_BIN="python2.7"
    fi
fi

echo "[munge] Using interpreter: $PYTHON_BIN ($($PYTHON_BIN --version 2>&1 || true))"

# ------------------------------------------------------------------ #
# Run munge_sumstats.py
# ------------------------------------------------------------------ #
echo "[munge] Running munge_sumstats.py for prefix: $OUTPUT_PREFIX"
echo "[munge] Sample size: $SAMPLE_SIZE"

"$PYTHON_BIN" "$MUNGE_SCRIPT" \
    --sumstats     "$FILTERED_FILE" \
    --N            "$SAMPLE_SIZE" \
    --out          "$OUTPUT_PREFIX" \
    --merge-alleles "$SNPLIST_FILE" \
    --maf-min      "$MAF_MIN" \
    --a1           A1 \
    --a2           A2 \
    --snp          SNP \
    --p            P \
    --signed-sumstats BETA,0

MUNGE_EXIT=$?
if [[ $MUNGE_EXIT -ne 0 ]]; then
    echo "ERROR: munge_sumstats.py exited with code $MUNGE_EXIT" >&2
    exit $MUNGE_EXIT
fi

# ------------------------------------------------------------------ #
# Verify output exists
# ------------------------------------------------------------------ #
EXPECTED_GZ="${OUTPUT_PREFIX}.sumstats.gz"
if [[ ! -f "$EXPECTED_GZ" ]]; then
    echo "ERROR: Expected output not found: $EXPECTED_GZ" >&2
    exit 1
fi

# ------------------------------------------------------------------ #
# Parse munge log to check SNP count
# ------------------------------------------------------------------ #
MUNGE_LOG="${OUTPUT_PREFIX}.log"
if [[ -f "$MUNGE_LOG" ]]; then
    # BUG FIX: munge_sumstats.py v1.0.1 reports remaining SNPs as:
    #   "X SNPs remain." (after each filter step)
    # The final count is on the last "SNPs remain." line.
    SNP_COUNT=$(grep -oP '^\d[\d,]+(?= SNPs remain)' "$MUNGE_LOG" | \
                tail -1 | tr -d ',' || echo "")
    # Also capture max chi2 to confirm chisq-max was applied.
    MAX_CHI2=$(grep -oP '(?<=Max chi\^2 = )[\d.]+' "$MUNGE_LOG" | tail -1 || echo "")
    if [[ -n "$SNP_COUNT" ]]; then
        echo "[munge] SNPs remaining after all filters: $SNP_COUNT"
        if (( SNP_COUNT < 100000 )); then
            echo "WARNING: Only $SNP_COUNT SNPs passed munge filters (expected > 500,000). " \
                 "Check rsid format and HM3 SNP list." >&2
        fi
    else
        echo "WARNING: Could not parse SNP count from munge log: $MUNGE_LOG" >&2
    fi
    if [[ -n "$MAX_CHI2" ]]; then
        echo "[munge] Max chi^2 after filtering: $MAX_CHI2"
        # Sanity check: our pre-filter should have removed chi^2 > CHISQ_MAX already.
        if (( $(echo "$MAX_CHI2 > $CHISQ_MAX" | bc -l 2>/dev/null || echo 0) )); then
            echo "WARNING: Max chi^2 ($MAX_CHI2) exceeds the pre-filter cutoff ($CHISQ_MAX)." >&2
        fi
    fi
else
    echo "WARNING: Munge log not found: $MUNGE_LOG"
fi

# ------------------------------------------------------------------ #
# Write done file
# ------------------------------------------------------------------ #
TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: munge_sumstats completed
Timestamp: $TIMESTAMP
Output: $EXPECTED_GZ
Sample size used: $SAMPLE_SIZE
HLA region removed (chr${HLA_CHR}:${HLA_START}-${HLA_END}): pre-filtered
Chisq-max applied (pre-filter): $CHISQ_MAX
MAF-min applied: $MAF_MIN
SNPs after all filters: ${SNP_COUNT:-unknown}
Max chi^2 after filtering: ${MAX_CHI2:-unknown}
EOF

echo "[munge] Done. Output: $EXPECTED_GZ"
