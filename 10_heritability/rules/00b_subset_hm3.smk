"""Rule 00b — Subset standardized GWAS to HM3 SNP list.

Uses per-trait ldscore_subdir from analysis.yml target_analysis and expects
w_hm3.snplist in that ldscore folder. Keeps only SNPs present in the list and
orders rows exactly as the SNP list order.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_traits, get_trait_hm3_snplist

RESULTS_DIR = get_results_dir()
ALL_TRAITS = get_all_traits()


rule subset_gwas_hm3:
    input:
        gwas = f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.standardized.tsv",
        validate_done = f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.validate.done",
        snplist = lambda wc: get_trait_hm3_snplist(wc.trait)
    output:
        subset = f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.tsv",
        report = f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.report.txt",
        done = f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.done"
    log:
        f"{RESULTS_DIR}/{{trait}}/log/00b_subset/{{trait}}.log"
    resources:
        mem_mb = 128000, time = "00:20:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.subset}) $(dirname {log})
        python scripts/subset_gwas_by_snplist.py \
            --input   {input.gwas} \
            --snplist {input.snplist} \
            --output  {output.subset} \
            --report  {output.report} \
            --done    {output.done} \
            > {log} 2>&1
        """


rule subset_gwas_hm3_all:
    """Aggregate 00b target: any dataset label triggers 00b for all traits."""
    input:
        expand(f"{RESULTS_DIR}/{{trait}}/00b_subset/{{trait}}.hm3_subset.done", trait=ALL_TRAITS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/00b_subset/subset_hm3_all.done"
    resources:
        mem_mb = 128000, time = "00:20:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: subset_gwas_hm3_all\n")
            fh.write(f"Traits: {','.join(ALL_TRAITS)}\n")
