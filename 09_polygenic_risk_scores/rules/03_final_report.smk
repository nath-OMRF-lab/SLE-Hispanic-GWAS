"""Rule 03 — Final Excel Report

Combines every target's summary (Step 02) into one Excel workbook: an
overview sheet with the full target x method x training-data results table
(AUC/R2 with 95% CI) and omnibus R2/AUC comparison plots, plus one sheet
per target with its own table and both comparison plots embedded as images.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_targets, get_software_module

RESULTS_DIR = get_results_dir()
ALL_TARGETS = get_all_targets()
R_MODULE    = get_software_module("r")


rule final_report:
    input:
        tables   = expand(f"{RESULTS_DIR}/02_target_summary/{{target}}.summary_table.tsv", target=ALL_TARGETS),
        plots    = expand(f"{RESULTS_DIR}/02_target_summary/{{target}}.base_comparison.png", target=ALL_TARGETS),
        plots_auc = expand(f"{RESULTS_DIR}/02_target_summary/{{target}}.auc_comparison.png", target=ALL_TARGETS),
        done_markers = expand(f"{RESULTS_DIR}/02_target_summary/{{target}}.summary.done", target=ALL_TARGETS)
    output:
        xlsx = f"{RESULTS_DIR}/03_final_report/prs_summary_report.xlsx",
        done = f"{RESULTS_DIR}/03_final_report/prs_summary_report.xlsx.done"
    params:
        targets    = ",".join(ALL_TARGETS),
        summary_dir = f"{RESULTS_DIR}/02_target_summary"
    log:
        f"{RESULTS_DIR}/log/final_report/final_report.log"
    resources:
        mem_mb = 16000, time = "00:20:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.xlsx}) $(dirname {log})
        module load {R_MODULE}
        Rscript scripts/final_report.R \
            --targets      {params.targets} \
            --summary-dir  {params.summary_dir} \
            --out-xlsx     {output.xlsx} \
            --done         {output.done} \
            > {log} 2>&1
        """
