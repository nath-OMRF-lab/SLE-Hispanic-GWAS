"""Rule 02 — Diagnose Sumstats

Produces QC diagnostics after harmonization:
  - QQ plot of p-values
  - Lambda GC (genomic inflation factor)
  - Z-score distribution histogram
  - Manhattan plot
  - SE vs N scatter
  - P vs BETA/SE consistency check
  - Fast LDSC intercept pre-estimate

Output is an HTML report. REVIEW before proceeding to munge.
"""

import sys
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_traits, get_software_module

RESULTS_DIR = get_results_dir()
ALL_TRAITS  = get_all_traits()
R_MODULE    = get_software_module("r")


rule diagnose_sumstats:
    input:
        harmonized = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.tsv",
        done       = f"{RESULTS_DIR}/{{trait}}/00d_refpanel/{{trait}}.refpanel.done"
    output:
        report = f"{RESULTS_DIR}/02_diagnostics/{{trait}}_diag_report.html",
        done   = f"{RESULTS_DIR}/02_diagnostics/{{trait}}.diag.done"
    log:
        f"{RESULTS_DIR}/log/diagnostics/{{trait}}.log"
    resources:
        mem_mb = 16000, time = "00:20:00", cores = 2
    shell:
        """
        mkdir -p $(dirname {output.report}) $(dirname {log})
        module load {R_MODULE}
        Rscript scripts/diagnose_sumstats.R \
            --input         {input.harmonized} \
            --trait         {wildcards.trait} \
            --output-report {output.report} \
            --done          {output.done} \
            > {log} 2>&1
        """
