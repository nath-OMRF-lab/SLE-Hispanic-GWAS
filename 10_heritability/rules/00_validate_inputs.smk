"""Rule 00 — Validate Inputs

Checks every GWAS file for existence, required columns, allele validity,
numeric effect sizes, p-value range, and sample size. Fails loudly on hard
errors; emits [WARNING] for soft issues.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_traits, get_trait_info

RESULTS_DIR = get_results_dir()
ALL_TRAITS  = get_all_traits()


rule validate_inputs:
    input:
        gwas = lambda wc: get_trait_info(wc.trait)["file"]
    output:
        report       = f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.validate.txt",
        standardized = f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.standardized.tsv",
        done         = f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.validate.done"
    log:
        f"{RESULTS_DIR}/{{trait}}/log/validate/{{trait}}.log"
    resources:
        mem_mb = 128000, time = "00:15:00", cores = 1
    run:
        import subprocess
        info = get_trait_info(wildcards.trait)
        os.makedirs(os.path.dirname(output.report), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        cmd = [
            "python", "scripts/validate_sumstats.py",
            "--input",         info["file"],
            "--trait",         wildcards.trait,
            "--chr-col",       info["chr"],
            "--pos-col",       info["pos"],
            "--rsid-col",      info["rsid"],
            "--rsid-extract",  str(info.get("rsid_extract", False)),
            "--a1-col",        info["A1"],
            "--a2-col",        info["A2"],
            "--beta-col",      info["beta"],
            "--se-col",        info["se"],
            "--p-col",         info["p"],
            "--n-col",         str(info.get("N_col") or ""),
            "--n-samples",     str(info.get("n") or ""),
            "--trait-type",    info.get("trait_type", "binary"),
            "--output-report", output.report,
            "--output-standardized", output.standardized,
            "--done",          output.done,
        ]
        with open(log[0], "w") as lf:
            subprocess.run(cmd, check=True, stdout=lf, stderr=subprocess.STDOUT)


rule validate_all:
    """Aggregate Step 0 target: any dataset label triggers validation for all traits."""
    input:
        expand(f"{RESULTS_DIR}/{{trait}}/00_validate/{{trait}}.validate.done", trait=ALL_TRAITS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/00_validate/validate_all.done"
    resources:
        mem_mb = 128000, time = "00:15:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: validate_all\n")
            fh.write(f"Traits: {','.join(ALL_TRAITS)}\n")
