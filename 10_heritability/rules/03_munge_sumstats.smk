"""Rule 03 — Munge Sumstats

Converts harmonized GWAS TSV to LDSC .sumstats.gz format using
ldsc/munge_sumstats.py (Python 2.7).

Input schema: SNP  A1  A2  BETA  SE  P  N  (already correct from rule 00d)
"""

import sys
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_traits, get_trait_hm3_snplist,
    get_analysis_value, get_software_module
)

RESULTS_DIR   = get_results_dir()
ALL_TRAITS    = get_all_traits()
MUNGE_SCRIPT  = get_analysis_value("munge_script")
PYTHON27_MOD  = get_software_module("python2.7")


rule munge_sumstats:
    input:
        harmonized = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.tsv",
        hm3        = lambda wc: get_trait_hm3_snplist(wc.trait),
        diag_done  = f"{RESULTS_DIR}/02_diagnostics/{{trait}}.diag.done"
    output:
        munged    = f"{RESULTS_DIR}/03_munged/{{trait}}.sumstats.gz",
        munge_log = f"{RESULTS_DIR}/03_munged/{{trait}}.log",
        done      = f"{RESULTS_DIR}/03_munged/{{trait}}.munge.done"
    log:
        f"{RESULTS_DIR}/log/munge/{{trait}}.log"
    resources:
        mem_mb = 128000, time = "01:00:00", cores = 2
    shell:
        """
        mkdir -p $(dirname {output.munged}) $(dirname {log})
        bash scripts/munge_sumstats.sh \
            --gwas-file      {input.harmonized} \
            --snplist-file   {input.hm3} \
            --output-prefix  {RESULTS_DIR}/03_munged/{wildcards.trait} \
            --sample-size    $(python3 scripts/get_n.py {input.harmonized}) \
            --munge-script   {MUNGE_SCRIPT} \
            --python-module  {PYTHON27_MOD} \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """


rule munge_sumstats_all:
    """Aggregate Step 03 target: any dataset label triggers munge for all traits."""
    input:
        expand(f"{RESULTS_DIR}/03_munged/{{trait}}.munge.done", trait=ALL_TRAITS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/03_munged/munge_sumstats_all.done"
    resources:
        mem_mb = 128000, time = "01:00:00", cores = 1
    run:
        import os
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: munge_sumstats_all\n")
            fh.write(f"Traits: {','.join(ALL_TRAITS)}\n")
