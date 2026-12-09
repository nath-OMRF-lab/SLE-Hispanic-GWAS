#!/usr/bin/env bash
# gcta_reml_h2.sh — GCTA GREML (AI-REML) heritability from a precomputed GRM
# + case/control phenotype (extracted from the GRM's own source .fam) +
# top genetic PCs as fixed-effect covariates (same PCA already computed for
# cov-LDSC, rule 11 - --cov-adjustment analog for GREML).
#
# Unlike LDSC's regression slope, GCTA's AI-REML constrains both variance
# components (V(G), V(e)) to be non-negative, so h2_obs = V(G)/Vp is
# structurally bounded in [0,1].
#
# Writes a results TSV in the SAME 12-column format as scripts/ldsc_h2.sh's
# h2.results (intercept/lambda_gc/mean_chi2/ratio are LDSC-regression-
# specific diagnostics that don't apply here, so those columns are "NA") -
# lets downstream reports parse GCTA rows with the exact same code as the
# other three methods.
#
# Usage: bash scripts/gcta_reml_h2.sh \
#            --bfile            results/11_covldsc/genotypes/clm_covldsc_maf_cm \
#            --grm-prefix       results/13_gcta/grm/clm \
#            --qcovar           results/11_covldsc/pca/clm_covldsc_pca.eigenvec \
#            --gcta-module      gcta/1.26.0 \
#            --threads          8 \
#            --trait            clm \
#            --out-prefix       results/13_gcta/h2/clm_gcta \
#            --samp-prev        0.188432 \
#            --pop-prev-start   0.0001 \
#            --pop-prev-end     0.01 \
#            --pop-prev-step    0.0001 \
#            --h2-results       results/13_gcta/h2/clm_gcta.h2.results \
#            --done-file        results/13_gcta/h2/clm_gcta.h2.done

set -euo pipefail

BFILE=""
GRM_PREFIX=""
QCOVAR=""
GCTA_MODULE=""
THREADS="1"
TRAIT=""
OUT_PREFIX=""
SAMP_PREV="0.5"
POP_PREV_START="0.0001"
POP_PREV_END="0.01"
POP_PREV_STEP="0.0001"
H2_RESULTS=""
DONE_FILE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bfile)            BFILE="$2";            shift 2 ;;
        --grm-prefix)       GRM_PREFIX="$2";       shift 2 ;;
        --qcovar)           QCOVAR="$2";            shift 2 ;;
        --gcta-module)      GCTA_MODULE="$2";      shift 2 ;;
        --threads)          THREADS="$2";           shift 2 ;;
        --trait)            TRAIT="$2";             shift 2 ;;
        --out-prefix)       OUT_PREFIX="$2";       shift 2 ;;
        --samp-prev)        SAMP_PREV="$2";         shift 2 ;;
        --pop-prev-start)   POP_PREV_START="$2";   shift 2 ;;
        --pop-prev-end)     POP_PREV_END="$2";     shift 2 ;;
        --pop-prev-step)    POP_PREV_STEP="$2";    shift 2 ;;
        --h2-results)       H2_RESULTS="$2";       shift 2 ;;
        --done-file)        DONE_FILE="$2";        shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

for var in BFILE GRM_PREFIX QCOVAR GCTA_MODULE TRAIT OUT_PREFIX H2_RESULTS DONE_FILE; do
    [[ -n "${!var}" ]] || { echo "ERROR: --${var//_/-} is required" >&2; exit 1; }
done
[[ -f "${BFILE}.fam" ]] || { echo "ERROR: ${BFILE}.fam not found" >&2; exit 1; }
[[ -f "${GRM_PREFIX}.grm.bin" ]] || { echo "ERROR: GRM not found: ${GRM_PREFIX}.grm.bin" >&2; exit 1; }
[[ -f "$QCOVAR" ]] || { echo "ERROR: qcovar file not found: $QCOVAR" >&2; exit 1; }

OUT_DIR="$(dirname "$H2_RESULTS")"
mkdir -p "$OUT_DIR"
# File prefix is keyed by OUT_PREFIX (= the Snakemake wildcard panel name),
# NOT TRAIT - they differ for the "hisp" panel (target_trait=hisp4_metal),
# and Snakemake's declared `output:` paths are panel-scoped, so a
# trait-scoped prefix here would silently write files Snakemake never
# looks for (this exact mismatch caused the hisp panel's REML job to be
# reported as failed - h2.results/sweep must land at OUT_PREFIX, whatever
# label TRAIT uses inside the results row itself).
REML_OUT="$OUT_PREFIX"

echo "[gcta-reml] Loading module: $GCTA_MODULE"
module load "$GCTA_MODULE" 2>/dev/null || echo "WARNING: gcta module load failed" >&2

# GCTA's REML step is linked against Intel MKL, which crashes with "Illegal
# instruction" on this cluster's AMD EPYC (cf0xx) nodes partway through the
# AI-REML iterations - confirmed via a direct on-node test: MKL's CPU
# dispatcher picks an Intel-only code path on "AuthenticAMD" CPUs. Forcing
# MKL's generic/compatible code path avoids the crash and reproduces
# byte-identical results to an Intel node run (verified: same V(G)/Vp to 6
# significant figures). Harmless (no-op) on Intel nodes.
export MKL_DEBUG_CPU_TYPE=5

# Phenotype file from the GRM's own source .fam (plink 1=control/2=case).
PHENO_FILE="${REML_OUT}.pheno"
awk '{print $1, $2, $6}' "${BFILE}.fam" > "$PHENO_FILE"

echo "[gcta-reml] Running REML for $TRAIT"
gcta --reml \
    --grm "$GRM_PREFIX" \
    --pheno "$PHENO_FILE" \
    --qcovar "$QCOVAR" \
    --out "$REML_OUT" \
    --thread-num "$THREADS" \
    > "${REML_OUT}.log" 2>&1 || {
        echo "ERROR: gcta --reml failed, see ${REML_OUT}.log" >&2
        cat "${REML_OUT}.log" >&2
        exit 1
    }

[[ -f "${REML_OUT}.hsq" ]] || { echo "ERROR: GCTA did not produce ${REML_OUT}.hsq" >&2; exit 1; }

# ------------------------------------------------------------------ #
# Parse .hsq -> results TSV (same 12-column schema as ldsc_h2.sh)
# ------------------------------------------------------------------ #
echo "[gcta-reml] Parsing ${REML_OUT}.hsq"
PYTHONPATH= python3 - <<PYEOF
import os
from statistics import NormalDist

hsq_path = "${REML_OUT}.hsq"
vals = {}
with open(hsq_path) as fh:
    next(fh)  # header
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            vals[parts[0]] = parts[1:]

h2_obs    = vals.get("V(G)/Vp", ["NA"])[0]
h2_obs_se = vals.get("V(G)/Vp", ["NA", "NA"])[1] if len(vals.get("V(G)/Vp", [])) > 1 else "NA"
n_indiv   = vals.get("n", ["NA"])[0]
pval      = vals.get("Pval", ["NA"])[0]

def h2_obs_to_liab(h2_obs_val, P, K):
    thresh = NormalDist().inv_cdf(1 - K)
    z = NormalDist().pdf(thresh)
    conversion_factor = K ** 2 * (1 - K) ** 2 / (P * (1 - P) * z ** 2)
    return h2_obs_val * conversion_factor

sweep_path = "${REML_OUT}.h2_liability_sweep.tsv"
samp_prev  = float("$SAMP_PREV")
pp_start   = float("$POP_PREV_START")
pp_end     = float("$POP_PREV_END")
pp_step    = float("$POP_PREV_STEP")

rows = []
h2_liab, h2_liab_se = "NA", "NA"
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
print(f"[gcta-reml] Liability-scale h2 sweep ({len(rows)} pop_prev values) written to {sweep_path}")

# n_snps from the GRM step's done file (sibling to this h2 run)
n_snps = "NA"
grm_done = "${GRM_PREFIX}.grm.done"
if os.path.exists(grm_done):
    with open(grm_done) as fh:
        for line in fh:
            if line.startswith("SNPs used:"):
                n_snps = line.split(":", 1)[1].strip()

warnings = []
try:
    h2_val = float(h2_obs) if h2_obs != "NA" else float("nan")
    if h2_val > 1 or h2_val < 0:
        warnings.append("h2_OBS IMPLAUSIBLE: check REML convergence")
    p_val = float(pval) if pval != "NA" else float("nan")
    if p_val > 0.05:
        warnings.append(f"NOT SIGNIFICANT: REML LRT p={pval}")
except ValueError:
    pass

header = "trait\th2_obs\th2_obs_se\th2_liab\th2_liab_se\tintercept\tintercept_se\tlambda_gc\tmean_chi2\tratio\tn_snps\twarnings"
row = "\t".join([
    "$TRAIT", h2_obs, h2_obs_se, h2_liab, h2_liab_se,
    "NA", "NA", "NA", "NA", "NA", n_snps,
    "; ".join(warnings) if warnings else "OK"
])

results_path = "${H2_RESULTS}"
os.makedirs(os.path.dirname(results_path) or ".", exist_ok=True)
with open(results_path, "w") as fh:
    fh.write(header + "\n" + row + "\n")
print(f"[gcta-reml] Results written to {results_path}")
for w in warnings:
    print(f"[gcta-reml] WARNING: {w}")
PYEOF

TIMESTAMP=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$DONE_FILE" <<EOF
DONE: gcta_reml_h2 for $TRAIT
Timestamp: $TIMESTAMP
GRM: $GRM_PREFIX
Pheno: $PHENO_FILE
Qcovar: $QCOVAR
hsq: ${REML_OUT}.hsq
Results: $H2_RESULTS
Liability sweep: ${REML_OUT}.h2_liability_sweep.tsv
EOF

echo "[gcta-reml] Completed: $TRAIT"
