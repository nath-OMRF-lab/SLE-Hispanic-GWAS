"""Regenerate the focused LAMR PRSice/PRS-CSx workbook and paired DeLong tests.

Public copy: the model list is read from configs/LAMR_requested_results.manifest.tsv,
which holds the article's eight main models (three PRS-CSx, five PRSice2).
scripts/build_lamr_requested_report.R runs a paired DeLong test for every pair
of models in the manifest and Benjamini-Hochberg-adjusts over those pairs
(8 models -> 28 pairs, as in the article). The working copy's manifest also
listed three PRS-CS models that the article does not report; they are left out
here. The R module name and the evaluation .fam now come from the configs
instead of being hard-coded.
"""

import csv
import sys
sys.path.append("utils")
from bioconfigme import get_target_info, get_software_module

LAMR_MANIFEST = "configs/LAMR_requested_results.manifest.tsv"


def _manifest_column(col):
    with open(LAMR_MANIFEST) as fh:
        return [row[col] for row in csv.DictReader(fh, delimiter="\t") if row.get(col)]


rule lamr_requested_report:
    input:
        manifest = LAMR_MANIFEST,
        fam = get_target_info("LAMR")["eval_fam"],
        summaries = _manifest_column("Summary"),
        scores = _manifest_column("Score"),
        coefficients = _manifest_column("Coefficients"),
    output:
        xlsx = f"{RESULTS_DIR}/03_final_report/LAMR_PRSice_PRScsx_results.xlsx",
        done = f"{RESULTS_DIR}/03_final_report/LAMR_PRSice_PRScsx_results.xlsx.done"
    params:
        r_module = get_software_module("r")
    log:
        f"{RESULTS_DIR}/log/final_report/LAMR_requested_results.log"
    resources:
        mem_mb = 8000, time = "00:15:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.xlsx}) $(dirname {log})
        module load {params.r_module}
        Rscript scripts/build_lamr_requested_report.R \
          --manifest {input.manifest} --fam {input.fam} \
          --out-xlsx {output.xlsx} --done {output.done} > {log} 2>&1
        """
