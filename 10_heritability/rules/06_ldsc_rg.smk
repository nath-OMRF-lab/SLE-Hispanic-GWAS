"""Rule 06 — LDSC Genetic Correlation

Computes genetic correlation (rg) between every pair of traits using
ldsc/ldsc.py --rg. Each pair gets its own job for parallelism and
independent restart on failure.
"""

import sys
import itertools
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_analysis_value, get_software_module,
    get_all_traits, get_trait_ldscore_dir, get_trait_ldscore_weights_dir
)

RESULTS_DIR   = get_results_dir()
LDSC_SCRIPT   = get_analysis_value("ldsc_script")
PYTHON27_MOD  = get_software_module("python2.7")
ALL_TRAITS    = get_all_traits()
SAMP_PREV     = get_analysis_value("ldsc_h2")["samp_prev"]
POP_PREV      = get_analysis_value("ldsc_h2")["pop_prev_start"]


def _rg_ldscore_dir(trait_a, trait_b):
    """Both traits in an rg pair must share one LD reference panel -- LDSC
    bivariate rg regresses on a single --ref-ld-chr/--w-ld-chr pair, so
    mixing e.g. an AMR-panel trait with a EUR-panel trait would silently
    apply the wrong panel to one of them. Fail loudly instead of guessing."""
    dir_a = get_trait_ldscore_dir(trait_a)
    dir_b = get_trait_ldscore_dir(trait_b)
    if dir_a != dir_b:
        raise ValueError(
            f"rg pair ({trait_a}, {trait_b}) uses mismatched LD panels "
            f"({dir_a} vs {dir_b}) -- plain LDSC rg needs a single shared "
            f"reference panel for both traits. Cross-ancestry pairs like "
            f"this need Popcorn (rules/08_popcorn.smk), not rule ldsc_rg."
        )
    return dir_a


rule ldsc_rg:
    input:
        munged_a       = lambda wc: f"{RESULTS_DIR}/03_munged/{wc.trait_a}.sumstats.gz",
        munged_b       = lambda wc: f"{RESULTS_DIR}/03_munged/{wc.trait_b}.sumstats.gz",
        done_a         = lambda wc: f"{RESULTS_DIR}/03_munged/{wc.trait_a}.munge.done",
        done_b         = lambda wc: f"{RESULTS_DIR}/03_munged/{wc.trait_b}.munge.done",
        h2_done_a      = lambda wc: f"{RESULTS_DIR}/05_h2/{wc.trait_a}.h2.done",
        h2_done_b      = lambda wc: f"{RESULTS_DIR}/05_h2/{wc.trait_b}.h2.done",
        ldscores_ready = f"{RESULTS_DIR}/04_ldscores/ldscores.ready"
    output:
        rg_log = f"{RESULTS_DIR}/06_rg/{{trait_a}}_vs_{{trait_b}}.rg.log",
        rg_tsv = f"{RESULTS_DIR}/06_rg/{{trait_a}}_vs_{{trait_b}}.rg.tsv",
        done   = f"{RESULTS_DIR}/06_rg/{{trait_a}}_vs_{{trait_b}}.rg.done"
    params:
        ldscore_dir = lambda wc: _rg_ldscore_dir(wc.trait_a, wc.trait_b),
        weights_dir = lambda wc: get_trait_ldscore_weights_dir(wc.trait_a)
    log:
        f"{RESULTS_DIR}/log/rg/{{trait_a}}_vs_{{trait_b}}.log"
    resources:
        mem_mb = 32000, time = "01:00:00", cores = 2
    shell:
        """
        mkdir -p $(dirname {output.rg_log}) $(dirname {log})
        bash scripts/ldsc_rg.sh \
            --trait-a        {wildcards.trait_a} \
            --trait-b        {wildcards.trait_b} \
            --munged-a       {input.munged_a} \
            --munged-b       {input.munged_b} \
            --ld-scores-dir  {params.ldscore_dir} \
            --weights-dir    {params.weights_dir} \
            --ldsc-script    {LDSC_SCRIPT} \
            --python-module  {PYTHON27_MOD} \
            --samp-prev      {SAMP_PREV} \
            --pop-prev       {POP_PREV} \
            --output-prefix  {RESULTS_DIR}/06_rg/{wildcards.trait_a}_vs_{wildcards.trait_b} \
            --rg-tsv         {output.rg_tsv} \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """
