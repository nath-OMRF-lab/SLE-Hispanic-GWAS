"""Rule 04 — Prepare / Validate LD Scores

Verifies that pre-computed LD score files exist for all 22 autosomes, for
every distinct LD score directory referenced by target_analysis.<trait>.ldscore_subdir
(e.g. resources/ldscores/euro/euro_ldscores, resources/ldscores/eas/eas_ldscores).
Expected files per chromosome: {chr}.l2.ldscore.gz, {chr}.l2.M, {chr}.l2.M_5_50

If LD scores are absent, download pre-computed scores, e.g.:
  wget https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2
  tar -xjf eur_w_ld_chr.tar.bz2 -C resources/ldscores/euro/
"""

import sys
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_traits, get_trait_ldscore_dir

RESULTS_DIR  = get_results_dir()
ALL_TRAITS   = get_all_traits()
CHROMOSOMES  = list(range(1, 23))

LDSCORE_DIRS = sorted(set(get_trait_ldscore_dir(t) for t in ALL_TRAITS))


def _ld_score_files():
    files = []
    for d in LDSCORE_DIRS:
        for c in CHROMOSOMES:
            files.append(f"{d}/{c}.l2.ldscore.gz")
            files.append(f"{d}/{c}.l2.M")
            files.append(f"{d}/{c}.l2.M_5_50")
    return files


rule check_ldscores:
    """Validate pre-computed LD scores exist for all 22 autosomes in every
    LD score directory used by target_analysis."""
    input:
        ldscore_files = _ld_score_files()
    output:
        ready = f"{RESULTS_DIR}/04_ldscores/ldscores.ready"
    params:
        dirs = LDSCORE_DIRS
    log:
        f"{RESULTS_DIR}/log/ldscores/check_ldscores.log"
    resources:
        mem_mb = 1000, time = "00:05:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.ready}) $(dirname {log})
        : > {output.ready}
        for d in {params.dirs}; do
            python3 scripts/check_ldscores.py \
                --ld-dir      "$d" \
                --ready-file  {output.ready}.tmp
            cat {output.ready}.tmp >> {output.ready}
            rm -f {output.ready}.tmp
        done 2>&1 | tee {log}
        """
