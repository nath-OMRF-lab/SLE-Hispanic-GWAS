"""Rule 00d — Harmonize each GWAS table to its own ref-panel alleles.

Uses trait-specific w_hm3.snplist (SNP/A1/A2) and enforces output A1/A2 to
match panel alleles used by LDSC for that trait.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_traits, get_trait_hm3_snplist

RESULTS_DIR = get_results_dir()
ALL_TRAITS = get_all_traits()


rule harmonize_to_refpanel:
    input:
        subset = f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.tsv",
        subset_done = f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.done",
        snplist = lambda wc: get_trait_hm3_snplist(wc.trait)
    output:
        harmonized = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.tsv",
        report = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.report.txt",
        done = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.done"
    log:
        f"{RESULTS_DIR}/{{trait}}/log/00d_refpanel/{{trait}}.log"
    resources:
        mem_mb = 128000, time = "00:30:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.harmonized}) $(dirname {log})
        python scripts/harmonize_to_refpanel.py \
            --input   {input.subset} \
            --snplist {input.snplist} \
            --output  {output.harmonized} \
            --report  {output.report} \
            --done    {output.done} \
            > {log} 2>&1
        """


rule harmonize_to_refpanel_all:
    """Aggregate 00d target: any dataset label triggers refpanel harmonization for all traits."""
    input:
        expand(f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.done", trait=ALL_TRAITS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/00d_refpanel/harmonize_refpanel_all.done"
    resources:
        mem_mb = 128000, time = "00:30:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: harmonize_to_refpanel_all\n")
            fh.write(f"Traits: {','.join(ALL_TRAITS)}\n")
