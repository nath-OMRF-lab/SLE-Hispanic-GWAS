#!/usr/bin/env bash
# ldsc_rg.sh — Run LDSC genetic correlation (ldsc/ldsc.py --rg) for a trait pair.
#
# Parses the output log and writes a TSV with key rg metrics.
#
# Usage: bash scripts/ldsc_rg.sh \
#            --trait-a        BJEUR \
#            --trait-b        Hisp \
#            --munged-a       results/03_munged/BJEUR.sumstats.gz \
#            --munged-b       results/03_munged/Hisp.sumstats.gz \
#            --ld-scores-dir  resources/ld_scores/eur_w_ld_chr \
#            --ldsc-script    ldsc/ldsc.py \
#            --python-module  python/2.7.18 \
#            --samp-prev      0.5 \
#            --pop-prev       0.0001 \
#            --output-prefix  results/06_rg/BJEUR_vs_Hisp \
#            --rg-tsv         results/06_rg/BJEUR_vs_Hisp.rg.tsv \
#            --done-file      results/06_rg/BJEUR_vs_Hisp.rg.done

set -euo pipefail

# ------------------------------------------------------------------ #
# Parse arguments
# ------------------------------------------------------------------ #
TRAIT_A=""
TRAIT_B=""
MUNGED_A=""
MUNGED_B=""
LD_SCORES_DIR=""
WEIGHTS_DIR=""
LDSC_SCRIPT=""
PYTHON_MODULE=""
SAMP_PREV="0.5"
POP_PREV="0.0001"
OUTPUT_PREFIX=""
RG_TSV=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --trait-a)        TRAIT_A="$2";        shift 2 ;;
        --trait-b)        TRAIT_B="$2";        shift 2 ;;
        --munged-a)       MUNGED_A="$2";       shift 2 ;;
        --munged-b)       MUNGED_B="$2";       shift 2 ;;
        --ld-scores-dir)  LD_SCORES_DIR="$2";  shift 2 ;;
        --weights-dir)    WEIGHTS_DIR="$2";    shift 2 ;;
        --ldsc-script)    LDSC_SCRIPT="$2";    shift 2 ;;
        --python-module)  PYTHON_MODULE="$2";  shift 2 ;;
        --samp-prev)      SAMP_PREV="$2";      shift 2 ;;
        --pop-prev)       POP_PREV="$2";       shift 2 ;;
        --output-prefix)  OUTPUT_PREFIX="$2";  shift 2 ;;
        --rg-tsv)         RG_TSV="$2";         shift 2 ;;
        --done-file)      DONE_FILE="$2";      shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in TRAIT_A TRAIT_B MUNGED_A MUNGED_B LD_SCORES_DIR WEIGHTS_DIR LDSC_SCRIPT PYTHON_MODULE OUTPUT_PREFIX RG_TSV DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

[[ -f "$MUNGED_A" ]] || { echo "ERROR: munged file not found: $MUNGED_A" >&2; exit 1; }
[[ -f "$MUNGED_B" ]] || { echo "ERROR: munged file not found: $MUNGED_B" >&2; exit 1; }
[[ -d "$LD_SCORES_DIR" ]] || { echo "ERROR: LD scores dir not found: $LD_SCORES_DIR" >&2; exit 1; }
[[ -d "$WEIGHTS_DIR"  ]] || { echo "ERROR: LD score weights dir not found: $WEIGHTS_DIR" >&2; exit 1; }

mkdir -p "$(dirname "$OUTPUT_PREFIX")"

# ------------------------------------------------------------------ #
# Load Python 2.7
# ------------------------------------------------------------------ #
echo "[rg] Loading module: $PYTHON_MODULE"
module load "$PYTHON_MODULE" 2>/dev/null || true
# module load is unreliable in non-interactive cluster-dispatched shells: it
# can silently no-op, or partially apply (e.g. set PYTHONPATH to the py2.7
# site-packages dir WITHOUT putting the py2.7 binary itself on PATH -- then
# whatever "python"/"python3" was already on PATH crashes trying to init
# py2-only encodings with that leaked PYTHONPATH). Resolve and use the
# absolute python2.7 binary directly instead of trusting module load, and
# clear PYTHONPATH so the environment is deterministic either way.
PY27_BIN="/usr/local/analysis/${PYTHON_MODULE}/bin"
export PATH="${PY27_BIN}:$PATH"
unset PYTHONPATH

# ------------------------------------------------------------------ #
# Determine trait types and set prevalence flags
# ------------------------------------------------------------------ #
TYPE_A=$(python3 scripts/get_trait_type.py "$TRAIT_A")
TYPE_B=$(python3 scripts/get_trait_type.py "$TRAIT_B")

# Use "nan" for quantitative traits in prevalence args
SP_A="$SAMP_PREV"; PP_A="$POP_PREV"
SP_B="$SAMP_PREV"; PP_B="$POP_PREV"
[[ "$TYPE_A" == "quantitative" ]] && SP_A="nan" && PP_A="nan"
[[ "$TYPE_B" == "quantitative" ]] && SP_B="nan" && PP_B="nan"

# ------------------------------------------------------------------ #
# Run LDSC rg
# ------------------------------------------------------------------ #
echo "[rg] Running genetic correlation: $TRAIT_A vs $TRAIT_B"
echo "[rg]   samp-prev: $SP_A,$SP_B   pop-prev: $PP_A,$PP_B"

PREV_FLAGS=""
if [[ "$SP_A" != "nan" || "$SP_B" != "nan" ]]; then
    PREV_FLAGS="--samp-prev ${SP_A},${SP_B} --pop-prev ${PP_A},${PP_B}"
fi

python "$LDSC_SCRIPT" \
    --rg         "${MUNGED_A},${MUNGED_B}" \
    --ref-ld-chr "${LD_SCORES_DIR}/" \
    --w-ld-chr   "${WEIGHTS_DIR}/" \
    --out        "${OUTPUT_PREFIX}" \
    $PREV_FLAGS

RG_LOG="${OUTPUT_PREFIX}.log"
if [[ ! -f "$RG_LOG" ]]; then
    echo "ERROR: LDSC rg log not found: $RG_LOG" >&2
    exit 1
fi
cp "$RG_LOG" "${OUTPUT_PREFIX}.rg.log"

# ------------------------------------------------------------------ #
# Parse rg log → TSV
# ------------------------------------------------------------------ #
echo "[rg] Parsing results from $RG_LOG"
python3 - <<PYEOF
import re, sys, os

log_path = "${RG_LOG}"
with open(log_path) as fh:
    content = fh.read()

# LDSC prints a summary table after "Summary of Genetic Correlation Results"
# Format: p1  p2  rg  se  z  p  h2_obs  h2_obs_se  h2_int  h2_int_se  gcov_int  gcov_int_se
header = "p1\tp2\trg\tse\tz\tp\th2_obs\th2_obs_se\th2_int\th2_int_se\tgcov_int\tgcov_int_se\twarnings"

# Find the results line in the log
results_section = re.search(
    r"Summary of Genetic Correlation Results\s*\n(.*?)\n(.*?)$",
    content, re.MULTILINE
)

row_data = "NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA"
warnings = []

if results_section:
    # The results line follows two header lines
    lines = content.split("Summary of Genetic Correlation Results")[-1].strip().splitlines()
    # Skip blank lines and find the data line
    data_lines = [l.strip() for l in lines if l.strip() and not l.startswith("p1")]
    if data_lines:
        parts = data_lines[0].split()
        if len(parts) >= 12:
            rg_val = parts[2]
            try:
                rg_float = float(rg_val)
                if abs(rg_float) > 1:
                    warnings.append(f"rg={rg_val} is outside (-1,1): implausible")
            except ValueError:
                if rg_val.lower() == "nan":
                    warnings.append("rg=nan: estimate failed (check h2 for both traits)")
            row_data = "\t".join(parts[:12]) + "\t" + ("; ".join(warnings) if warnings else "OK")
else:
    # Try fallback grep for rg value
    m = re.search(r"Genetic Correlation:\s*([\d.eE+\-NnAa]+)\s*\(([\d.eE+\-NnAa]+)\)", content)
    if m:
        row_data = "$TRAIT_A\t$TRAIT_B\t" + m.group(1) + "\t" + m.group(2) + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tparsed from log"

rg_tsv = "${RG_TSV}"
os.makedirs(os.path.dirname(rg_tsv) or ".", exist_ok=True)
with open(rg_tsv, "w") as fh:
    fh.write(header + "\n" + row_data + "\n")
print(f"[rg] TSV written: {rg_tsv}")
for w in warnings:
    print(f"[rg] WARNING: {w}", file=sys.stderr)
PYEOF

# ------------------------------------------------------------------ #
# Done file
# ------------------------------------------------------------------ #
TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: ldsc_rg $TRAIT_A vs $TRAIT_B
Timestamp: $TIMESTAMP
Log: ${OUTPUT_PREFIX}.rg.log
TSV: $RG_TSV
EOF

echo "[rg] Completed: $TRAIT_A vs $TRAIT_B"
