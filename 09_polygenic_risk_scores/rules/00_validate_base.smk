"""Rule 00 — Validate Base GWAS

Checks every base (discovery) GWAS file for existence, required columns,
allele validity, numeric effect sizes, p-value range, and sample size.
Fails loudly on hard errors; emits [WARNING] for soft issues. Writes a
standardized SNP/CHR/POS/A1/A2/BETA/SE/P/N table that Step 01 hands to
PRSice-2.

Bases with an `rsid_recover` block in data.yaml (see
utils/bioconfigme.get_base_rsid_recover_config) are read from Step 00e's
rsID-recovered file (rules/00e_recover_rsid.smk) instead of the raw file --
get_base_file_for_validation resolves which one applies.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_bases, get_base_info,
    get_base_rsid_recover_config, get_base_file_for_validation
)

RESULTS_DIR = get_results_dir()
ALL_BASES   = get_all_bases()


rule validate_base:
    input:
        gwas = lambda wc: get_base_file_for_validation(wc.base),
        recover_done = lambda wc: (
            f"{RESULTS_DIR}/00e_recover_rsid/{wc.base}.recover.done"
            if get_base_rsid_recover_config(wc.base) is not None else []
        )
    output:
        report       = f"{RESULTS_DIR}/00_validate_base/{{base}}.validate.txt",
        standardized = f"{RESULTS_DIR}/00_validate_base/{{base}}.standardized.tsv",
        done         = f"{RESULTS_DIR}/00_validate_base/{{base}}.validate.done"
    log:
        f"{RESULTS_DIR}/log/validate_base/{{base}}.log"
    resources:
        mem_mb = 64000, time = "00:20:00", cores = 1
    run:
        import subprocess
        info = get_base_info(wildcards.base)
        gwas_file = get_base_file_for_validation(wildcards.base)
        os.makedirs(os.path.dirname(output.report), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        cmd = [
            "python3", "scripts/validate_gwas.py",
            "--input",         gwas_file,
            "--base",          wildcards.base,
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
            "--effect-scale",  info.get("effect_scale", "beta"),
            "--exclude-ambiguous", str(info.get("exclude_ambiguous", False)),
            "--output-report", output.report,
            "--output-standardized", output.standardized,
            "--done",          output.done,
        ]
        with open(log[0], "w") as lf:
            subprocess.run(cmd, check=True, stdout=lf, stderr=subprocess.STDOUT)


rule validate_base_all:
    """Aggregate Step 00 target: validate every base GWAS."""
    input:
        expand(f"{RESULTS_DIR}/00_validate_base/{{base}}.validate.done", base=ALL_BASES)
    output:
        done = f"{RESULTS_DIR}/00_validate_base/validate_base_all.done"
    resources:
        mem_mb = 8000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: validate_base_all\n")
            fh.write(f"Bases: {','.join(ALL_BASES)}\n")
