#!/bin/bash
set -euo pipefail

CHR=""
HAPCOUNT_FILES=""
DOSAGE_FILES=""
ANCESTRY_LABELS=""
REFERENCE_ANCESTRY=""
PHENOTYPE=""
PHENOTYPE_FORMAT=""
FAM_CASE_CODE="2"
FAM_CONTROL_CODE="1"
TABLE_IID_COLUMN="IID"
TABLE_PHENO_COLUMN="PHENO"
PCA_ENABLED="false"
PCA_FILE=""
PCA_FORMAT="plink_eigenvec"
PCA_HAS_HEADER="false"
PCA_FID_COLUMN="FID"
PCA_IID_COLUMN="IID"
PCA_N_PCS="10"
MIN_HAP_COUNT="10"
HAIL_MIN_PARTITIONS="32"
OUTPUT_TSV=""
SCRIPT_PATH=""
PYTHON_MODULE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --chr)
            CHR="$2"
            shift 2
            ;;
        --hapcount-files)
            HAPCOUNT_FILES="$2"
            shift 2
            ;;
        --dosage-files)
            DOSAGE_FILES="$2"
            shift 2
            ;;
        --ancestry-labels)
            ANCESTRY_LABELS="$2"
            shift 2
            ;;
        --reference-ancestry)
            REFERENCE_ANCESTRY="$2"
            shift 2
            ;;
        --phenotype)
            PHENOTYPE="$2"
            shift 2
            ;;
        --phenotype-format)
            PHENOTYPE_FORMAT="$2"
            shift 2
            ;;
        --fam-case-code)
            FAM_CASE_CODE="$2"
            shift 2
            ;;
        --fam-control-code)
            FAM_CONTROL_CODE="$2"
            shift 2
            ;;
        --table-iid-column)
            TABLE_IID_COLUMN="$2"
            shift 2
            ;;
        --table-phenotype-column)
            TABLE_PHENO_COLUMN="$2"
            shift 2
            ;;
        --pca-enabled)
            PCA_ENABLED="$2"
            shift 2
            ;;
        --pca-file)
            PCA_FILE="$2"
            shift 2
            ;;
        --pca-format)
            PCA_FORMAT="$2"
            shift 2
            ;;
        --pca-has-header)
            PCA_HAS_HEADER="$2"
            shift 2
            ;;
        --pca-fid-column)
            PCA_FID_COLUMN="$2"
            shift 2
            ;;
        --pca-iid-column)
            PCA_IID_COLUMN="$2"
            shift 2
            ;;
        --pca-n-pcs)
            PCA_N_PCS="$2"
            shift 2
            ;;
        --min-hap-count)
            MIN_HAP_COUNT="$2"
            shift 2
            ;;
        --hail-min-partitions)
            HAIL_MIN_PARTITIONS="$2"
            shift 2
            ;;
        --output-tsv)
            OUTPUT_TSV="$2"
            shift 2
            ;;
        --script-path)
            SCRIPT_PATH="$2"
            shift 2
            ;;
        --python-module)
            PYTHON_MODULE="$2"
            shift 2
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 2
            ;;
    esac
done

if [[ -z "$CHR" || -z "$HAPCOUNT_FILES" || -z "$DOSAGE_FILES" || -z "$ANCESTRY_LABELS" || -z "$REFERENCE_ANCESTRY" || -z "$PHENOTYPE" || -z "$PHENOTYPE_FORMAT" || -z "$OUTPUT_TSV" || -z "$SCRIPT_PATH" ]]; then
    echo "Missing required arguments" >&2
    exit 2
fi

IFS=',' read -ra HAP_ARRAY <<< "$HAPCOUNT_FILES"
IFS=',' read -ra DOSE_ARRAY <<< "$DOSAGE_FILES"

for f in "${HAP_ARRAY[@]}" "${DOSE_ARRAY[@]}" "$PHENOTYPE" "$SCRIPT_PATH"; do
    if [[ ! -f "$f" ]]; then
        echo "Required file not found: $f" >&2
        exit 1
    fi
done

if [[ "$PCA_ENABLED" == "true" || "$PCA_ENABLED" == "1" || "$PCA_ENABLED" == "yes" ]]; then
    if [[ -z "$PCA_FILE" || ! -f "$PCA_FILE" ]]; then
        echo "PCA covariates are enabled but the PCA file was not found: $PCA_FILE" >&2
        exit 1
    fi
fi

mkdir -p "$(dirname "$OUTPUT_TSV")"

if ! type module >/dev/null 2>&1; then
    if [[ -f /etc/profile.d/modules.sh ]]; then
        source /etc/profile.d/modules.sh
    elif [[ -f /usr/share/Modules/init/bash ]]; then
        source /usr/share/Modules/init/bash
    fi
fi

if [[ -n "$PYTHON_MODULE" ]] && type module >/dev/null 2>&1; then
    if ! module load "$PYTHON_MODULE"; then
        echo "Warning: failed to load requested python module '$PYTHON_MODULE'; falling back to python in PATH" >&2
    fi
fi

PYTHON_BIN=""
if command -v python3 >/dev/null 2>&1; then
    PYTHON_BIN="python3"
elif command -v python >/dev/null 2>&1; then
    PYTHON_BIN="python"
fi

if [[ -z "$PYTHON_BIN" ]]; then
    echo "python3/python is required but was not found in PATH" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
DEPS_ROOT="${HAIL_USERBASE:-$HOME/.local}"
LOCK_DIR="$PROJECT_ROOT/.deps/.hail_install_lock"
HAIL_INSTALLER="$PROJECT_ROOT/scripts/install_hail_local.sh"

mkdir -p "$DEPS_ROOT" "$PROJECT_ROOT/.deps"

export PYTHONUSERBASE="$DEPS_ROOT"
export PATH="$PYTHONUSERBASE/bin:$PATH"

USER_SITE="$($PYTHON_BIN - <<'PY'
import site
print(site.getusersitepackages())
PY
)"

if [[ -n "$USER_SITE" ]]; then
    if [[ -n "${PYTHONPATH:-}" ]]; then
        export PYTHONPATH="$USER_SITE:$PYTHONPATH"
    else
        export PYTHONPATH="$USER_SITE"
    fi
fi

PYVER="$($PYTHON_BIN - <<'PY'
import sys
print(f"{sys.version_info.major}.{sys.version_info.minor}")
PY
)"
HAIL_MARKER="$PROJECT_ROOT/.deps/hail_installed_py${PYVER}.ok"

# Discover ALL site-packages dirs where hail's deps are installed (they may
# span multiple locations when $HOME differs between install-time and runtime)
HAIL_DEP_SITES="$($PYTHON_BIN -m pip show hail pyspark py4j rich hailtop 2>/dev/null | grep '^Location:' | cut -d' ' -f2 | sort -u)"
for dep_site in $HAIL_DEP_SITES; do
    if [[ -d "$dep_site" ]]; then
        case ":${PYTHONPATH:-}:" in
            *":$dep_site:"*) ;;
            *) echo "Adding dependency site to PYTHONPATH: $dep_site" >&2
               export PYTHONPATH="${dep_site}${PYTHONPATH:+:$PYTHONPATH}" ;;
        esac
    fi
done

# Prepend PySpark's bundled py4j zip (resolves py4j.java_gateway)
for dep_site in $HAIL_DEP_SITES; do
    for zipf in "$dep_site"/pyspark/python/lib/py4j-*.zip; do
        if [[ -f "$zipf" ]]; then
            echo "Using PySpark bundled py4j: $zipf" >&2
            export PYTHONPATH="$zipf:$PYTHONPATH"
            break 2
        fi
    done
done

# One-shot repair: verify core hail deps import, force-reinstall broken ones
REPAIR_MARKER="$PROJECT_ROOT/.deps/hail_deps_repaired_py${PYVER}.ok"
if [[ ! -f "$REPAIR_MARKER" ]]; then
    NEEDS_REPAIR=false
    for dep_pkg in rich py4j hailtop pyspark; do
        if ! "$PYTHON_BIN" -c "import $dep_pkg" >/dev/null 2>&1; then
            NEEDS_REPAIR=true
            break
        fi
    done
    if $NEEDS_REPAIR; then
        echo "Broken hail dependencies detected; force-reinstalling hail==0.2.137 and all deps" >&2
        "$PYTHON_BIN" -m pip install --user --force-reinstall "hail==0.2.137" 2>&1 || true
        date +"%Y-%m-%dT%H:%M:%S" > "$REPAIR_MARKER"
    else
        date +"%Y-%m-%dT%H:%M:%S" > "$REPAIR_MARKER"
    fi
fi

if ! "$PYTHON_BIN" -c "import hail" >/dev/null 2>&1; then
    LOCK_WAIT=0
    while ! mkdir "$LOCK_DIR" 2>/dev/null; do
        sleep 2
        LOCK_WAIT=$((LOCK_WAIT + 2))
        if [[ $LOCK_WAIT -ge 120 ]]; then
            echo "Stale lock ($LOCK_DIR); breaking after 120s" >&2
            rmdir "$LOCK_DIR" 2>/dev/null || rm -rf "$LOCK_DIR" 2>/dev/null || true
            LOCK_WAIT=0
        fi
    done
    trap 'rmdir "$LOCK_DIR" >/dev/null 2>&1 || true' EXIT

    if [[ ! -f "$HAIL_MARKER" ]] || ! "$PYTHON_BIN" -c "import hail" >/dev/null 2>&1; then
        echo "hail not found in $PYTHON_BIN; installing once into $PYTHONUSERBASE" >&2
        bash "$HAIL_INSTALLER" --python-module "$PYTHON_MODULE" --user-base "$PYTHONUSERBASE" --skip-init-check
        "$PYTHON_BIN" -c "import hail" >/dev/null 2>&1
        date +"%Y-%m-%dT%H:%M:%S" > "$HAIL_MARKER"
    fi

    rmdir "$LOCK_DIR" >/dev/null 2>&1 || true
    trap - EXIT
fi

if ! command -v java >/dev/null 2>&1; then
    if type module >/dev/null 2>&1; then
        module load java >/dev/null 2>&1 || module load jdk >/dev/null 2>&1 || module load openjdk >/dev/null 2>&1 || true
    fi
fi

if command -v java >/dev/null 2>&1; then
    JAVA_BIN_REAL="$(readlink -f "$(command -v java)")"
    if [[ "$JAVA_BIN_REAL" == */bin/java ]]; then
        export JAVA_HOME="${JAVA_BIN_REAL%/bin/java}"
    fi
fi

if [[ -z "${JAVA_HOME:-}" ]] || [[ ! -x "${JAVA_HOME}/bin/java" ]]; then
    echo "JAVA_HOME is not set and java was not auto-detected. Hail/Spark requires Java on compute nodes." >&2
    exit 1
fi

"$PYTHON_BIN" "$SCRIPT_PATH" \
    --chr "$CHR" \
    --hapcount-files "$HAPCOUNT_FILES" \
    --dosage-files "$DOSAGE_FILES" \
    --ancestry-labels "$ANCESTRY_LABELS" \
    --reference-ancestry "$REFERENCE_ANCESTRY" \
    --phenotype "$PHENOTYPE" \
    --phenotype-format "$PHENOTYPE_FORMAT" \
    --fam-case-code "$FAM_CASE_CODE" \
    --fam-control-code "$FAM_CONTROL_CODE" \
    --table-iid-column "$TABLE_IID_COLUMN" \
    --table-phenotype-column "$TABLE_PHENO_COLUMN" \
    --pca-enabled "$PCA_ENABLED" \
    --pca-file "$PCA_FILE" \
    --pca-format "$PCA_FORMAT" \
    --pca-has-header "$PCA_HAS_HEADER" \
    --pca-fid-column "$PCA_FID_COLUMN" \
    --pca-iid-column "$PCA_IID_COLUMN" \
    --pca-n-pcs "$PCA_N_PCS" \
    --min-hap-count "$MIN_HAP_COUNT" \
    --hail-min-partitions "$HAIL_MIN_PARTITIONS" \
    --output-tsv "$OUTPUT_TSV"
