"""Rule 05 — LDSC Heritability

Estimates SNP heritability (h²) for each trait using ldsc/ldsc.py --h2.

  - Binary traits:  sweeps a range of population prevalences; reports both
                    observed-scale and liability-scale h²
  - QT traits:      single run without prevalence flags
  - Uses the single-step regression (--two-step is not supported by LDSC
    when --ref-ld-chr is a partitioned/multi-annotation LD score set, e.g.
    the baselineLD model)

Per-trait h2 parameters (samp_prev, pop_prev_start/end/step) are read from
each trait's target_analysis.<trait>.ldsc_h2 block in configs/analysis.yml.
"""

import sys
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_traits, get_trait_target_analysis, get_trait_ldscore_dir,
    get_trait_ldscore_weights_dir, get_analysis_value, get_software_module
)

RESULTS_DIR  = get_results_dir()
ALL_TRAITS   = get_all_traits()
LDSC_SCRIPT  = get_analysis_value("ldsc_script")
PYTHON27_MOD = get_software_module("python2.7")


def _trait_h2_params(trait):
    """Per-trait heritability params from target_analysis.<trait>.ldsc_h2."""
    ta = get_trait_target_analysis(trait)
    h2 = ta.get("ldsc_h2", {}) or {}
    return {
        "samp_prev":      h2.get("samp_prev", h2.get("sample_prevalence", 0.5)),
        "pop_prev_start": h2.get("pop_prev_start", 0.0001),
        "pop_prev_end":   h2.get("pop_prev_end", 0.01),
        "pop_prev_step":  h2.get("pop_prev_step", 0.0001),
    }


rule ldsc_h2:
    input:
        munged         = f"{RESULTS_DIR}/03_munged/{{trait}}.sumstats.gz",
        munge_done     = f"{RESULTS_DIR}/03_munged/{{trait}}.munge.done",
        ldscores_ready = f"{RESULTS_DIR}/04_ldscores/ldscores.ready"
    output:
        h2_log     = f"{RESULTS_DIR}/05_h2/{{trait}}.h2.log",
        h2_results = f"{RESULTS_DIR}/05_h2/{{trait}}.h2.results",
        done       = f"{RESULTS_DIR}/05_h2/{{trait}}.h2.done"
    params:
        ldscore_dir = lambda wc: get_trait_ldscore_dir(wc.trait),
        weights_dir = lambda wc: get_trait_ldscore_weights_dir(wc.trait),
        h2          = lambda wc: _trait_h2_params(wc.trait)
    log:
        f"{RESULTS_DIR}/log/h2/{{trait}}.log"
    resources:
        mem_mb = 32000, time = "01:00:00", cores = 2
    shell:
        """
        mkdir -p $(dirname {output.h2_log}) $(dirname {log})
        bash scripts/ldsc_h2.sh \
            --munged-sumstats  {input.munged} \
            --ld-scores-dir    {params.ldscore_dir} \
            --weights-dir      {params.weights_dir} \
            --output-prefix    {RESULTS_DIR}/05_h2/{wildcards.trait} \
            --ldsc-script      {LDSC_SCRIPT} \
            --python-module    {PYTHON27_MOD} \
            --trait            {wildcards.trait} \
            --trait-type       $(python3 scripts/get_trait_type.py {wildcards.trait}) \
            --samp-prev        {params.h2[samp_prev]} \
            --pop-prev-start   {params.h2[pop_prev_start]} \
            --pop-prev-end     {params.h2[pop_prev_end]} \
            --pop-prev-step    {params.h2[pop_prev_step]} \
            --h2-results       {output.h2_results} \
            --done-file        {output.done} \
            2>&1 | tee {log}
        """


rule ldsc_h2_all:
    """Aggregate Step 05 target: any dataset label triggers h2 estimation for all traits."""
    input:
        expand(f"{RESULTS_DIR}/05_h2/{{trait}}.h2.done", trait=ALL_TRAITS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/05_h2/ldsc_h2_all.done"
    resources:
        mem_mb = 32000, time = "01:00:00", cores = 1
    run:
        import os
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: ldsc_h2_all\n")
            fh.write(f"Traits: {','.join(ALL_TRAITS)}\n")
