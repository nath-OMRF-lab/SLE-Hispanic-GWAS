"""Rule 02 — Per-Target Summary

For each target, aggregates the .summary file from every (method, base) run
it was scored with — across all enabled methods (PRSice/PRS-CS/PRS-CSx/
LDpred2, see bioconfigme.get_target_summary_manifest) — into one comparison
table + bar plot, so you can see at a glance which method x base combination
predicts that target best.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_targets, get_target_summary_manifest, get_software_module
)

RESULTS_DIR = get_results_dir()
ALL_TARGETS = get_all_targets()
R_MODULE    = get_software_module("r")


def _target_summary_inputs(wc):
    return [row["done"] for row in get_target_summary_manifest(wc.target)]


rule target_summary:
    input:
        _target_summary_inputs
    output:
        manifest = f"{RESULTS_DIR}/02_target_summary/{{target}}.manifest.tsv",
        table    = f"{RESULTS_DIR}/02_target_summary/{{target}}.summary_table.tsv",
        plot     = f"{RESULTS_DIR}/02_target_summary/{{target}}.base_comparison.png",
        plot_auc = f"{RESULTS_DIR}/02_target_summary/{{target}}.auc_comparison.png",
        done     = f"{RESULTS_DIR}/02_target_summary/{{target}}.summary.done"
    log:
        f"{RESULTS_DIR}/log/target_summary/{{target}}.log"
    resources:
        mem_mb = 8000, time = "00:15:00", cores = 1
    run:
        import subprocess
        rows = get_target_summary_manifest(wildcards.target)
        if not rows:
            raise ValueError(
                f"Target '{wildcards.target}' has no (method, base) runs to summarize "
                "— check configs/analysis.yml methods.*.enabled and base_exclude"
            )

        os.makedirs(os.path.dirname(output.manifest), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        with open(output.manifest, "w") as fh:
            fh.write("method\tbase\tsummary\n")
            for row in rows:
                fh.write(f"{row['method']}\t{row['base']}\t{row['summary']}\n")

        cmd = (
            f"module load {R_MODULE} 2>/dev/null || true; "
            f"Rscript scripts/target_summary.R "
            f"--target {wildcards.target} "
            f"--manifest {output.manifest} "
            f"--out-table {output.table} "
            f"--out-plot {output.plot} "
            f"--out-plot-auc {output.plot_auc} "
            f"--done {output.done}"
        )
        with open(log[0], "w") as lf:
            subprocess.run(["bash", "-lc", cmd], check=True, stdout=lf, stderr=subprocess.STDOUT)


rule target_summary_all:
    """Aggregate Step 02 target: summarize every target."""
    input:
        expand(f"{RESULTS_DIR}/02_target_summary/{{target}}.summary.done", target=ALL_TARGETS)
    output:
        done = f"{RESULTS_DIR}/02_target_summary/target_summary_all.done"
    resources:
        mem_mb = 4000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: target_summary_all\n")
            fh.write(f"Targets: {','.join(ALL_TARGETS)}\n")
