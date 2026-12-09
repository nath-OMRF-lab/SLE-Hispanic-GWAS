"""Rule 01c — Run PRS-CSx (joint multi-ancestry mode)

One run per target, combining every ancestry-labelled non-self base
(bioconfigme.get_prscsx_group) jointly in a single PRS-CSx MCMC run with
--meta=True, rather than one run per (target, base) pair like the other
three methods — this is PRS-CSx's actual intended use case (coupling
priors across populations), not a like-for-like single-base comparison.
Targets with fewer than 2 eligible bases are skipped (that degenerates to
plain PRS-CS, whose rule is not part of this public copy).

Split into two stages, one Snakemake job PER CHROMOSOME rather than one job
looping over all 22 sequentially — PRS-CSx's own README recommends this too
("Parallel computation for the 22 autosomes is recommended"); the coupling
across populations happens WITHIN a chromosome, not across chromosomes, so
this changes nothing about the result:
  - run_prscsx_chrom: one job per (label, chrom) — scripts/run_prscsx_chrom.sh
  - merge_prscsx: one job per label, concatenates all 22 chromosome META
    outputs, scores the target, evaluates — scripts/merge_prscsx.sh
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_all_targets, get_target_info, get_prscsx_groups,
    get_prscsx_group_by_name,
    get_prscs_prscsx_config, get_software_module, is_method_enabled,
    get_evaluation_config
)

RESULTS_DIR  = get_results_dir()
PRSCSX_CFG   = get_prscs_prscsx_config()
R_MODULE     = get_software_module("r")
PLINK_MODULE = get_software_module("plink")
EVAL_CFG     = get_evaluation_config()

CHROMS = [str(c) for c in range(1, 23)]

PRSCSX_RUNS = []
if is_method_enabled("prscsx"):
    PRSCSX_RUNS = [(t, g["name"]) for t in get_all_targets() for g in get_prscsx_groups(t)]
PRSCSX_LABELS = [f"{t}_prscsx_{g}" for t, g in PRSCSX_RUNS]


def _label_to_target(label):
    return label.split("_prscsx_", 1)[0]


def _label_to_group(label):
    return label.split("_prscsx_", 1)[1]


def _group_pairs(label):
    return get_prscsx_group_by_name(_label_to_target(label), _label_to_group(label))["pairs"]


rule run_prscsx_chrom:
    input:
        base_std_files = lambda wc: [
            f"{RESULTS_DIR}/00_validate_base/{b}.standardized.tsv"
            for b, _ in _group_pairs(wc.label)
        ],
        base_done_files = lambda wc: [
            f"{RESULTS_DIR}/00_validate_base/{b}.validate.done"
            for b, _ in _group_pairs(wc.label)
        ],
        target_done = lambda wc: f"{RESULTS_DIR}/00b_validate_target/{_label_to_target(wc.label)}.validate.done",
        target_bim  = lambda wc: get_target_info(_label_to_target(wc.label))["bed_prefix"] + ".bim"
    output:
        weights_chr = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.chr{{chrom}}.weights.txt",
        population_weights_chr = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.chr{{chrom}}.population_weights.tsv"
    params:
        base_names      = lambda wc: ",".join(b for b, _ in _group_pairs(wc.label)),
        base_ancestries = lambda wc: ",".join(a for _, a in _group_pairs(wc.label)),
        base_std_joined = lambda wc, input: ",".join(input.base_std_files),
        target_prefix   = lambda wc: get_target_info(_label_to_target(wc.label))["bed_prefix"],
        out_dir         = lambda wc: f"{RESULTS_DIR}/01c_prscsx/{wc.label}"
    log:
        f"{RESULTS_DIR}/log/prscsx/{{label}}.chr{{chrom}}.log"
    resources:
        mem_mb = 32000, time = "24:00:00", cores = PRSCSX_CFG.get("threads", 4)
    shell:
        """
        mkdir -p {params.out_dir} $(dirname {log})
        bash scripts/run_prscsx_chrom.sh \
            --base-names       {params.base_names} \
            --base-ancestries  {params.base_ancestries} \
            --base-std-files   {params.base_std_joined} \
            --target-prefix    {params.target_prefix} \
            --prscsx-py        {PRSCSX_CFG[software_dir]}/PRScsx/PRScsx.py \
            --python-bin       {PRSCSX_CFG[python_bin]} \
            --ref-dir          {PRSCSX_CFG[ld_ref_dir]} \
            --out-dir          {params.out_dir} \
            --label            {wildcards.label} \
            --chrom            {wildcards.chrom} \
            --phi              "{PRSCSX_CFG[phi]}" \
            --n-iter           {PRSCSX_CFG[prscsx_n_iter]} \
            --n-burnin         {PRSCSX_CFG[prscsx_n_burnin]} \
            --thin             {PRSCSX_CFG[thin]} \
            --seed             {PRSCSX_CFG[seed]} \
            --threads          {resources.cores} \
            --out-weights      {output.weights_chr} \
            --out-population-weights {output.population_weights_chr} \
            2>&1 | tee {log}
        """


rule merge_prscsx:
    input:
        weights_chrs = lambda wc: [f"{RESULTS_DIR}/01c_prscsx/{wc.label}/{wc.label}.chr{c}.weights.txt" for c in CHROMS],
        population_weights_chrs = lambda wc: [f"{RESULTS_DIR}/01c_prscsx/{wc.label}/{wc.label}.chr{c}.population_weights.tsv" for c in CHROMS],
        target_fam   = lambda wc: get_target_info(_label_to_target(wc.label)).get("eval_fam") or (get_target_info(_label_to_target(wc.label))["bed_prefix"] + ".fam")
    output:
        summary = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.summary",
        weights = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.weights.txt",
        # Public copy: the two files below were always written by
        # scripts/merge_prscsx.sh; they are declared here so that rule
        # lamr_requested_report can depend on them in a fresh run.
        profile = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.profile",
        stacking_weights = f"{RESULTS_DIR}/01c_prscsx/{{label}}/{{label}}.stacking_weights.tsv",
        done    = f"{RESULTS_DIR}/01c_prscsx/{{label}}.prscsx.done"
    params:
        base_names    = lambda wc: ",".join(b for b, _ in _group_pairs(wc.label)),
        report_base   = lambda wc: get_prscsx_group_by_name(_label_to_target(wc.label), _label_to_group(wc.label))["label"],
        target_name   = lambda wc: _label_to_target(wc.label),
        target_prefix = lambda wc: get_target_info(_label_to_target(wc.label))["bed_prefix"],
        trait_type    = lambda wc: get_target_info(_label_to_target(wc.label)).get("trait_type", "binary"),
        prevalence    = lambda wc: get_target_info(_label_to_target(wc.label)).get("pop_prevalence", ""),
        out_dir       = lambda wc: f"{RESULTS_DIR}/01c_prscsx/{wc.label}",
        weights_chrs_joined = lambda wc, input: ",".join(input.weights_chrs),
        population_weights_chrs_joined = lambda wc, input: ",".join(input.population_weights_chrs)
    log:
        f"{RESULTS_DIR}/log/prscsx/{{label}}.merge.log"
    resources:
        mem_mb = 16000, time = "00:30:00", cores = 2
    shell:
        """
        mkdir -p {params.out_dir} $(dirname {log})
        bash scripts/merge_prscsx.sh \
            --weights-chrs   {params.weights_chrs_joined} \
            --population-weights-chrs {params.population_weights_chrs_joined} \
            --target-prefix  {params.target_prefix} \
            --target-name    {params.target_name} \
            --target-fam     {input.target_fam} \
            --trait-type     {params.trait_type} \
            --prevalence     "{params.prevalence}" \
            --base-names     {params.base_names} \
            --report-base    "{params.report_base}" \
            --out-dir        {params.out_dir} \
            --label          {wildcards.label} \
            --n-boot         {EVAL_CFG[n_boot]} \
            --ci-level       {EVAL_CFG[ci_level]} \
            --eval-seed      {EVAL_CFG[seed]} \
            --r-module       {R_MODULE} \
            --plink-module   {PLINK_MODULE} \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """


rule run_prscsx_all:
    """Aggregate Step 01c target: run PRS-CSx's joint mode for every eligible target."""
    input:
        expand(f"{RESULTS_DIR}/01c_prscsx/{{label}}.prscsx.done", label=PRSCSX_LABELS)
    output:
        done = f"{RESULTS_DIR}/01c_prscsx/run_prscsx_all.done"
    resources:
        mem_mb = 8000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: run_prscsx_all\n")
            fh.write(f"Runs: {','.join(PRSCSX_LABELS)}\n")
