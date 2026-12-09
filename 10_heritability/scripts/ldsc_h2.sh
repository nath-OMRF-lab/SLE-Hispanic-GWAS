#!/usr/bin/env bash
# ldsc_h2.sh — Run LDSC heritability estimation (ldsc/ldsc.py --h2).
#
# For binary traits: a single LDSC run WITHOUT --samp-prev/--pop-prev, so
#   LDSC reports "Total Observed scale h2" (passing --samp-prev/--pop-prev
#   makes LDSC report ONLY "Total Liability scale h2" at that one K and
#   omit the observed-scale line entirely, which breaks parsing). The full
#   pop_prev sweep's liability-scale h2 — including the headline value at
#   pop_prev_start — is then computed analytically from h2_obs/h2_obs_se
#   (h2_obs_to_liab is a closed-form rescaling; it does not require
#   rerunning the regression, and is numerically identical to what LDSC's
#   own --samp-prev/--pop-prev would have produced at that K).
# For quantitative traits: single run without prevalence flags.
# Parses the LDSC log and writes a TSV with key metrics.
#
# Usage: bash scripts/ldsc_h2.sh \
#            --munged-sumstats  results/03_munged/TRAIT.sumstats.gz \
#            --ld-scores-dir    resources/ldscores/euro/euro_ldscores \
#            --weights-dir      resources/ldscores/euro/euro_weights \
#            --output-prefix    results/05_h2/TRAIT \
#            --ldsc-script      ldsc/ldsc.py \
#            --python-module    python/2.7.18 \
#            --trait            TRAIT \
#            --trait-type       binary \
#            --samp-prev        0.5 \
#            --pop-prev-start   0.0001 \
#            --pop-prev-end     0.01 \
#            --pop-prev-step    0.0001 \
#            --h2-results       results/05_h2/TRAIT.h2.results \
#            --done-file        results/05_h2/TRAIT.h2.done

set -euo pipefail

# ------------------------------------------------------------------ #
# Parse arguments
# ------------------------------------------------------------------ #
MUNGED_SUMSTATS=""
LD_SCORES_DIR=""
WEIGHTS_DIR=""
OUTPUT_PREFIX=""
LDSC_SCRIPT=""
PYTHON_MODULE=""
TRAIT=""
TRAIT_TYPE="binary"
SAMP_PREV="0.5"
POP_PREV_START="0.0001"
POP_PREV_END="0.01"
POP_PREV_STEP="0.0001"
H2_RESULTS=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --munged-sumstats)  MUNGED_SUMSTATS="$2";  shift 2 ;;
        --ld-scores-dir)    LD_SCORES_DIR="$2";    shift 2 ;;
        --weights-dir)      WEIGHTS_DIR="$2";      shift 2 ;;
        --output-prefix)    OUTPUT_PREFIX="$2";    shift 2 ;;
        --ldsc-script)      LDSC_SCRIPT="$2";      shift 2 ;;
        --python-module)    PYTHON_MODULE="$2";    shift 2 ;;
        --trait)            TRAIT="$2";            shift 2 ;;
        --trait-type)       TRAIT_TYPE="$2";       shift 2 ;;
        --samp-prev)        SAMP_PREV="$2";        shift 2 ;;
        --pop-prev-start)   POP_PREV_START="$2";   shift 2 ;;
        --pop-prev-end)     POP_PREV_END="$2";     shift 2 ;;
        --pop-prev-step)    POP_PREV_STEP="$2";    shift 2 ;;
        --h2-results)       H2_RESULTS="$2";       shift 2 ;;
        --done-file)        DONE_FILE="$2";        shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

# Validate
for var in MUNGED_SUMSTATS LD_SCORES_DIR WEIGHTS_DIR OUTPUT_PREFIX LDSC_SCRIPT PYTHON_MODULE TRAIT H2_RESULTS DONE_FILE; do
    if [[ -z "${!var}" ]]; then
        echo "ERROR: --${var//_/-} is required" >&2; exit 1
    fi
done

[[ -f "$MUNGED_SUMSTATS" ]] || { echo "ERROR: munged file not found: $MUNGED_SUMSTATS" >&2; exit 1; }
[[ -d "$LD_SCORES_DIR"   ]] || { echo "ERROR: LD scores dir not found: $LD_SCORES_DIR" >&2; exit 1; }
[[ -d "$WEIGHTS_DIR"     ]] || { echo "ERROR: LD score weights dir not found: $WEIGHTS_DIR" >&2; exit 1; }
[[ -f "$LDSC_SCRIPT"     ]] || { echo "ERROR: LDSC script not found: $LDSC_SCRIPT" >&2; exit 1; }

mkdir -p "$(dirname "$OUTPUT_PREFIX")"

# ------------------------------------------------------------------ #
# Load Python 2.7
# ------------------------------------------------------------------ #
echo "[h2] Loading module: $PYTHON_MODULE"
module load "$PYTHON_MODULE" 2>/dev/null || \
    echo "WARNING: module load failed — ensure Python 2.7 in PATH" >&2

# ------------------------------------------------------------------ #
# Run LDSC
# ------------------------------------------------------------------ #
BEST_LOG=""

if [[ "$TRAIT_TYPE" == "quantitative" ]]; then
    # Single run — no prevalence flags
    RUN_OUT="${OUTPUT_PREFIX}_quant"
    echo "[h2] Running quantitative h² for $TRAIT"
    python "$LDSC_SCRIPT" \
        --h2         "$MUNGED_SUMSTATS" \
        --ref-ld-chr "${LD_SCORES_DIR}/" \
        --w-ld-chr   "${WEIGHTS_DIR}/" \
        --out        "$RUN_OUT"
    BEST_LOG="${RUN_OUT}.log"
else
    # Binary trait: a single LDSC run WITHOUT prevalence flags, so LDSC
    # reports "Total Observed scale h2" (see header note above for why
    # --samp-prev/--pop-prev are deliberately omitted here). The full
    # pop_prev sweep — including the value at pop_prev_start — is computed
    # analytically below from this one run's h2_obs/h2_obs_se.
    RUN_OUT="${OUTPUT_PREFIX}_binary"
    echo "[h2] Running binary h² for $TRAIT (samp_prev=$SAMP_PREV, pop_prev=$POP_PREV_START)"
    python "$LDSC_SCRIPT" \
        --h2         "$MUNGED_SUMSTATS" \
        --ref-ld-chr "${LD_SCORES_DIR}/" \
        --w-ld-chr   "${WEIGHTS_DIR}/" \
        --out        "$RUN_OUT"
    BEST_LOG="${RUN_OUT}.log"
fi

# Copy the representative log to the canonical name
if [[ -f "$BEST_LOG" ]]; then
    cp "$BEST_LOG" "${OUTPUT_PREFIX}.h2.log"
else
    echo "ERROR: Expected LDSC log not found: $BEST_LOG" >&2
    exit 1
fi

# ------------------------------------------------------------------ #
# Parse LDSC log → results TSV
# ------------------------------------------------------------------ #
echo "[h2] Parsing results from ${OUTPUT_PREFIX}.h2.log"
PYTHONPATH= python3 - <<PYEOF
import re, sys, os, datetime

log_path = "${OUTPUT_PREFIX}.h2.log"
with open(log_path) as fh:
    content = fh.read()

def extract(pattern, text, default="NA"):
    m = re.search(pattern, text)
    return m.group(1).strip() if m else default

h2_obs         = extract(r"Total Observed scale h2:\s*([\d.eE+\-]+)\s*\(", content)
h2_obs_se      = extract(r"Total Observed scale h2:\s*[\d.eE+\-]+\s*\(([\d.eE+\-]+)\)", content)
intercept      = extract(r"Intercept:\s*([\d.eE+\-]+)\s*\(", content)
intercept_se   = extract(r"Intercept:\s*[\d.eE+\-]+\s*\(([\d.eE+\-]+)\)", content)
lambda_gc      = extract(r"Lambda GC:\s*([\d.eE+\-]+)", content)
mean_chi2      = extract(r"Mean Chi\^2:\s*([\d.eE+\-]+)", content)
ratio          = extract(r"Ratio:\s*([\d.eE+\-]+)", content)
n_snps         = extract(r"After merging with regression SNP LD,\s*(\d[\d,]*)\s*SNPs remain", content)
n_snps         = n_snps.replace(",", "")

# ------------------------------------------------------------------ #
# Binary traits: liability-scale h2 sweep over pop_prev, computed
# analytically from the single h2_obs/h2_obs_se estimate above (no need
# to rerun LDSC per pop_prev value). This also supplies the headline
# h2_liab/h2_liab_se (at pop_prev_start) written to h2_results below,
# since LDSC only prints "Total Liability scale h2" when --samp-prev/
# --pop-prev are passed on the command line, which we deliberately do not
# do (see header note) so that "Total Observed scale h2" is always present.
# ------------------------------------------------------------------ #
from statistics import NormalDist

def h2_obs_to_liab(h2_obs_val, P, K):
    thresh = NormalDist().inv_cdf(1 - K)
    z = NormalDist().pdf(thresh)
    conversion_factor = K ** 2 * (1 - K) ** 2 / (P * (1 - P) * z ** 2)
    return h2_obs_val * conversion_factor

h2_liab    = "NA"
h2_liab_se = "NA"

if "$TRAIT_TYPE" != "quantitative":
    sweep_path = "${OUTPUT_PREFIX}.h2_liability_sweep.tsv"
    samp_prev  = float("$SAMP_PREV")
    pp_start   = float("$POP_PREV_START")
    pp_end     = float("$POP_PREV_END")
    pp_step    = float("$POP_PREV_STEP")

    rows = []
    try:
        h2o    = float(h2_obs)
        h2o_se = float(h2_obs_se)
        val = pp_start
        while val <= pp_end + pp_step / 2:
            K = round(val, 6)
            rows.append((K, h2_obs_to_liab(h2o, samp_prev, K), h2_obs_to_liab(h2o_se, samp_prev, K)))
            val += pp_step
        if rows:
            h2_liab, h2_liab_se = f"{rows[0][1]:.6g}", f"{rows[0][2]:.6g}"
    except ValueError:
        pass

    with open(sweep_path, "w") as fh:
        fh.write("pop_prev\th2_liab\th2_liab_se\n")
        for K, h2l, h2lse in rows:
            fh.write(f"{K}\t{h2l:.6g}\t{h2lse:.6g}\n")
    print(f"[h2] Liability-scale h2 sweep ({len(rows)} pop_prev values) written to {sweep_path}")

# Warnings
warnings = []
try:
    if float(intercept) > 1.1:
        warnings.append("INTERCEPT>1.1: possible stratification")
    h2_val = float(h2_obs) if h2_obs != "NA" else float("nan")
    if h2_val > 1 or h2_val < 0:
        warnings.append("h2_OBS IMPLAUSIBLE: check BETA scale and SNP filter")
except ValueError:
    pass

header = "trait\th2_obs\th2_obs_se\th2_liab\th2_liab_se\tintercept\tintercept_se\tlambda_gc\tmean_chi2\tratio\tn_snps\twarnings"
row = "\t".join([
    "$TRAIT", h2_obs, h2_obs_se, h2_liab, h2_liab_se,
    intercept, intercept_se, lambda_gc, mean_chi2, ratio, n_snps,
    "; ".join(warnings) if warnings else "OK"
])

results_path = "${H2_RESULTS}"
os.makedirs(os.path.dirname(results_path) or ".", exist_ok=True)
with open(results_path, "w") as fh:
    fh.write(header + "\n" + row + "\n")
print(f"[h2] Results written to {results_path}")
for w in warnings:
    print(f"[h2] WARNING: {w}", file=sys.stderr)
PYEOF

# ------------------------------------------------------------------ #
# Done file
# ------------------------------------------------------------------ #
TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: ldsc_h2 for $TRAIT
Timestamp: $TIMESTAMP
Trait type: $TRAIT_TYPE
Log: ${OUTPUT_PREFIX}.h2.log
Results: $H2_RESULTS
Liability sweep (binary only): ${OUTPUT_PREFIX}.h2_liability_sweep.tsv
EOF

echo "[h2] Completed: $TRAIT"
