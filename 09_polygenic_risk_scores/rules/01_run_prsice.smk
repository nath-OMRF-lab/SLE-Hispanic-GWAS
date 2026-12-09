"""Rule 01 — Run PRSice-2

Computes a polygenic risk score for every (target, base) pair — every
target genotype dataset scored against every base GWAS except the base
matching its own cohort name (see bioconfigme.get_target_bases; that
exclusion exists because e.g. LAMR-base and LAMR-target are the same
underlying individual-level genotypes, so scoring would be circular).

Uses the target's ancestry-matched 1000G reference panel for LD clumping
(configs/analysis.yml refpanels), and PRSice's own native output includes
the bar plot, high-resolution p-value-threshold plot, and quantile strata
plot (see scripts/run_prsice.sh).
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_targets, get_target_info, get_target_bases,
    get_refpanel_prefix, get_prsice_params, get_prsice_paths,
    get_software_module, get_evaluation_config
)

RESULTS_DIR  = get_results_dir()
ALL_TARGETS  = get_all_targets()
PRSICE_R, PRSICE_BIN = get_prsice_paths()
R_MODULE     = get_software_module("r")
PARAMS       = get_prsice_params()
EVAL_CFG     = get_evaluation_config()

RUN_PAIRS = []
for t in ALL_TARGETS:
    for b in get_target_bases(t):
        RUN_PAIRS.append((t, b))
RUN_LABELS = [f"{t}_vs_{b}" for t, b in RUN_PAIRS]


def _label_to_pair(label):
    # Labels are "{target}_vs_{base}"; target/base names never contain
    # "_vs_" themselves so this split is unambiguous.
    t, b = label.split("_vs_")
    return t, b


rule run_prsice:
    input:
        base_std      = lambda wc: f"{RESULTS_DIR}/00_validate_base/{_label_to_pair(wc.label)[1]}.standardized.tsv",
        base_done     = lambda wc: f"{RESULTS_DIR}/00_validate_base/{_label_to_pair(wc.label)[1]}.validate.done",
        target_done   = lambda wc: f"{RESULTS_DIR}/00b_validate_target/{_label_to_pair(wc.label)[0]}.validate.done",
        target_bed    = lambda wc: get_target_info(_label_to_pair(wc.label)[0])["bed_prefix"] + ".bed",
        refpanel_extract = lambda wc: f"{RESULTS_DIR}/00c_refpanel/{get_target_info(_label_to_pair(wc.label)[0])['ancestry']}.extract.snplist"
    output:
        summary           = f"{RESULTS_DIR}/01_prsice/{{label}}/{{label}}.summary",
        prsice            = f"{RESULTS_DIR}/01_prsice/{{label}}/{{label}}.prsice",
        best              = f"{RESULTS_DIR}/01_prsice/{{label}}/{{label}}.best",
        snp               = f"{RESULTS_DIR}/01_prsice/{{label}}/{{label}}.snp",
        evaluated_summary = f"{RESULTS_DIR}/01_prsice/{{label}}/{{label}}.evaluated.summary",
        done              = f"{RESULTS_DIR}/01_prsice/{{label}}.prsice.done"
    params:
        base_name     = lambda wc: _label_to_pair(wc.label)[1],
        target_name   = lambda wc: _label_to_pair(wc.label)[0],
        target_prefix = lambda wc: get_target_info(_label_to_pair(wc.label)[0])["bed_prefix"],
        ld_prefix     = lambda wc: get_refpanel_prefix(get_target_info(_label_to_pair(wc.label)[0])["ancestry"]),
        trait_type    = lambda wc: get_target_info(_label_to_pair(wc.label)[0]).get("trait_type", "binary"),
        prevalence    = lambda wc: get_target_info(_label_to_pair(wc.label)[0]).get("pop_prevalence", ""),
        out_dir       = lambda wc: f"{RESULTS_DIR}/01_prsice/{wc.label}",
        eval_fam      = lambda wc: get_target_info(_label_to_pair(wc.label)[0]).get("eval_fam", "")
    log:
        f"{RESULTS_DIR}/log/prsice/{{label}}.log"
    resources:
        mem_mb = 64000, time = "04:00:00", cores = 4
    shell:
        """
        mkdir -p {params.out_dir} $(dirname {log})
        bash scripts/run_prsice.sh \
            --base-file      {input.base_std} \
            --base-name      {params.base_name} \
            --target-prefix  {params.target_prefix} \
            --target-name    {params.target_name} \
            --ld-prefix      {params.ld_prefix} \
            --out-dir        {params.out_dir} \
            --label          {wildcards.label} \
            --trait-type     {params.trait_type} \
            --prsice-r       {PRSICE_R} \
            --prsice-bin     {PRSICE_BIN} \
            --r-module       {R_MODULE} \
            --clump-kb       {PARAMS[clump_kb]} \
            --clump-r2       {PARAMS[clump_r2]} \
            --clump-p        {PARAMS[clump_p]} \
            --bar-levels     "{PARAMS[bar_levels]}" \
            --fastscore      {PARAMS[fastscore]} \
            --lower          {PARAMS[lower]} \
            --upper          {PARAMS[upper]} \
            --interval       {PARAMS[interval]} \
            --perm           {PARAMS[perm]} \
            --keep-ambig     {PARAMS[keep_ambig]} \
            --prevalence     "{params.prevalence}" \
            --threads        {resources.cores} \
            --extra-flags    "{PARAMS[extra_flags]}" \
            --extract-file   {input.refpanel_extract} \
            --n-boot         {EVAL_CFG[n_boot]} \
            --ci-level       {EVAL_CFG[ci_level]} \
            --eval-seed      {EVAL_CFG[seed]} \
            --eval-fam       "{params.eval_fam}" \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """


rule run_prsice_all:
    """Aggregate Step 01 target: run PRSice for every (target, base) pair."""
    input:
        expand(f"{RESULTS_DIR}/01_prsice/{{label}}.prsice.done", label=RUN_LABELS)
    output:
        done = f"{RESULTS_DIR}/01_prsice/run_prsice_all.done"
    resources:
        mem_mb = 8000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: run_prsice_all\n")
            fh.write(f"Runs: {','.join(RUN_LABELS)}\n")
