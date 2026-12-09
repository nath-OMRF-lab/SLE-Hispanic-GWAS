"""Rule 00b — Validate Target Genotypes

Checks every target PLINK fileset (.bed/.bim/.fam) exists, is non-empty, and
(for binary traits reading phenotype from .fam) has usable case/control
counts in the affection-status column.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_targets, get_target_info

RESULTS_DIR = get_results_dir()
ALL_TARGETS = get_all_targets()


rule validate_target:
    input:
        bed = lambda wc: get_target_info(wc.target)["bed_prefix"] + ".bed",
        bim = lambda wc: get_target_info(wc.target)["bed_prefix"] + ".bim",
        fam = lambda wc: get_target_info(wc.target)["bed_prefix"] + ".fam"
    output:
        report = f"{RESULTS_DIR}/00b_validate_target/{{target}}.validate.txt",
        done   = f"{RESULTS_DIR}/00b_validate_target/{{target}}.validate.done"
    log:
        f"{RESULTS_DIR}/log/validate_target/{{target}}.log"
    resources:
        mem_mb = 8000, time = "00:10:00", cores = 1
    run:
        import subprocess
        info = get_target_info(wildcards.target)
        os.makedirs(os.path.dirname(output.report), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        cmd = [
            "python3", "scripts/validate_target.py",
            "--bed-prefix",    info["bed_prefix"],
            "--target",        wildcards.target,
            "--trait-type",    info.get("trait_type", "binary"),
            "--pheno-source",  info.get("pheno_source", "fam"),
            "--output-report", output.report,
            "--done",          output.done,
        ]
        with open(log[0], "w") as lf:
            subprocess.run(cmd, check=True, stdout=lf, stderr=subprocess.STDOUT)


rule validate_target_all:
    """Aggregate Step 00b target: validate every target genotype fileset."""
    input:
        expand(f"{RESULTS_DIR}/00b_validate_target/{{target}}.validate.done", target=ALL_TARGETS)
    output:
        done = f"{RESULTS_DIR}/00b_validate_target/validate_target_all.done"
    resources:
        mem_mb = 8000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: validate_target_all\n")
            fh.write(f"Targets: {','.join(ALL_TARGETS)}\n")
