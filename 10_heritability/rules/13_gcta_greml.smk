"""Rule 13 — GCTA GREML Heritability (Individual-Level, Variance-Component)

LDSC/cov-LDSC/Popcorn (rules 05, 08, 11) all estimate heritability from a
GWAS summary-statistic regression (chi^2 vs. a genetic-similarity score).
For the small (n=1,512-8,286), weak-signal (mean chi^2 barely >1) Hispanic
cohorts in this project, that regression slope is too imprecise to reliably
land in [0,1] - every one of LAMR/MEX/MEX123/CLM came back h2_obs>1
(impossible) under all three of those methods, and diagnosis showed the
regression intercept was never actually inflated (ruling out the "wrong
reference panel" admixture-LD story - it's a fundamental power problem, not
a fixable methodological artifact for summary-stat regression methods).

GCTA GREML (Yang et al. 2011, AJHG) is a structurally different estimator:
it computes a realized genetic relationship matrix (GRM) from individual-
level genotypes, then estimates the genetic and residual variance
components (V(G), V(e)) by AI-REML directly against the phenotype - not by
regressing a per-SNP GWAS statistic. GCTA constrains both variance
components to be non-negative by default, so h2_obs = V(G)/Vp is
STRUCTURALLY bounded in [0,1]; it cannot report an "impossible" point
estimate the way an unconstrained regression slope can.

Reuses the SAME in-sample, MAF-filtered, KING-relatedness-filtered genotype
panels and PCA already computed for cov-LDSC (rule 11) - no re-prep needed,
keeps the comparison directly apples-to-apples with the cov-LDSC numbers.

Three steps per panel (configs/analysis.yml: gcta_panels - hisp, lamr, mex,
mex123, clm):
  1. gcta_grm  - restrict to the project's standard ~1.2M HapMap3 SNP list
     (GCTA's GRM step is O(N^2*M) in time AND memory; the full ~5.6-5.9M-SNP
     panel OOM-killed in testing), then compute the GRM.
  2. gcta_reml - AI-REML variance-component estimation: phenotype = the
     panel's own case/control status (from its .fam, extracted fresh), plus
     the panel's already-computed top 10 genetic PCs (rule 11's PCA output)
     as fixed-effect covariates - the GREML analog of cov-LDSC's --cov
     PC-adjustment. Writes results in the SAME 12-column TSV schema as
     scripts/ldsc_h2.sh's h2.results (LDSC-regression-specific columns
     intercept/lambda_gc/mean_chi2/ratio are "NA" - not applicable to REML),
     so downstream reports can parse GCTA rows with identical code.
"""

import sys
sys.path.append("utils")
from bioconfigme import (
    get_results_dir, get_gcta_panels, get_gcta_panel_value,
    get_trait_target_analysis, get_software_module
)

RESULTS_DIR = get_results_dir()
GCTA_PANELS = get_gcta_panels()

PLINK_MODULE = get_software_module("plink")
GCTA_MODULE  = get_software_module("gcta")

wildcard_constraints:
    panel = "(" + "|".join(GCTA_PANELS) + ")"


def _target_trait(panel):
    return get_gcta_panel_value(panel, "target_trait")


def _h2_params(panel):
    ta = get_trait_target_analysis(_target_trait(panel))
    h2 = ta.get("ldsc_h2", {}) or {}
    return {
        "samp_prev":      h2.get("samp_prev", h2.get("sample_prevalence", 0.5)),
        "pop_prev_start": h2.get("pop_prev_start", 0.0001),
        "pop_prev_end":   h2.get("pop_prev_end", 0.01),
        "pop_prev_step":  h2.get("pop_prev_step", 0.0001),
    }


rule gcta_grm:
    """HM3-restrict + build the GRM for one panel."""
    input:
        bed = lambda wc: f"{get_gcta_panel_value(wc.panel, 'genotypes_bfile')}.bed",
        bim = lambda wc: f"{get_gcta_panel_value(wc.panel, 'genotypes_bfile')}.bim",
        fam = lambda wc: f"{get_gcta_panel_value(wc.panel, 'genotypes_bfile')}.fam",
        hm3_snplist = lambda wc: get_gcta_panel_value(wc.panel, "hm3_snplist")
    output:
        grm_bin = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.bin",
        grm_id  = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.id",
        grm_n   = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.N.bin",
        done    = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.done"
    params:
        bfile   = lambda wc: get_gcta_panel_value(wc.panel, "genotypes_bfile"),
        threads = lambda wc: get_gcta_panel_value(wc.panel, "threads")
    log:
        f"{RESULTS_DIR}/log/gcta/grm_{{panel}}.log"
    resources:
        # 2026-09-08: bumped from 06:00:00 -- the hisp_yuc panel's GRM ran
        # past 6h (unclear why; old hisp panel's GRM took only 1h42m despite
        # having MORE HM3-restricted SNPs than hisp_yuc's 135,968, so this
        # isn't simple N*M scaling -- possibly node contention). Bumping the
        # budget so a resubmit after a timeout kill doesn't need a second
        # manual edit.
        mem_mb = 64000, time = "18:00:00", cores = 8
    shell:
        """
        mkdir -p $(dirname {output.done}) $(dirname {log})
        bash scripts/gcta_grm.sh \
            --bfile          {params.bfile} \
            --hm3-snplist    {input.hm3_snplist} \
            --plink-module   {PLINK_MODULE} \
            --gcta-module    {GCTA_MODULE} \
            --threads        {params.threads} \
            --out-prefix     {RESULTS_DIR}/13_gcta/grm/{wildcards.panel} \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """


rule gcta_reml:
    """AI-REML variance-component h2 for one panel, using its own GRM,
    case/control phenotype, and top-PC covariates."""
    input:
        fam     = lambda wc: f"{get_gcta_panel_value(wc.panel, 'genotypes_bfile')}.fam",
        grm_bin = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.bin",
        grm_done = f"{RESULTS_DIR}/13_gcta/grm/{{panel}}.grm.done",
        qcovar  = lambda wc: get_gcta_panel_value(wc.panel, "pca_eigenvec")
    output:
        h2_results = f"{RESULTS_DIR}/13_gcta/h2/{{panel}}_gcta.h2.results",
        sweep      = f"{RESULTS_DIR}/13_gcta/h2/{{panel}}_gcta.h2_liability_sweep.tsv",
        done       = f"{RESULTS_DIR}/13_gcta/h2/{{panel}}_gcta.h2.done"
    params:
        bfile   = lambda wc: get_gcta_panel_value(wc.panel, "genotypes_bfile"),
        threads = lambda wc: get_gcta_panel_value(wc.panel, "threads"),
        trait   = lambda wc: _target_trait(wc.panel),
        h2      = lambda wc: _h2_params(wc.panel)
    log:
        f"{RESULTS_DIR}/log/gcta/reml_{{panel}}.log"
    resources:
        mem_mb = 16000, time = "02:00:00", cores = 4
    shell:
        """
        mkdir -p $(dirname {output.done}) $(dirname {log})
        bash scripts/gcta_reml_h2.sh \
            --bfile            {params.bfile} \
            --grm-prefix       {RESULTS_DIR}/13_gcta/grm/{wildcards.panel} \
            --qcovar           {input.qcovar} \
            --gcta-module      {GCTA_MODULE} \
            --threads          {params.threads} \
            --trait            {params.trait} \
            --out-prefix       {RESULTS_DIR}/13_gcta/h2/{wildcards.panel}_gcta \
            --samp-prev        {params.h2[samp_prev]} \
            --pop-prev-start   {params.h2[pop_prev_start]} \
            --pop-prev-end     {params.h2[pop_prev_end]} \
            --pop-prev-step    {params.h2[pop_prev_step]} \
            --h2-results       {output.h2_results} \
            --done-file        {output.done} \
            2>&1 | tee {log}
        """


rule gcta_all:
    """Aggregate Step 13 target: GCTA GREML h2 for every configured panel."""
    input:
        expand(f"{RESULTS_DIR}/13_gcta/h2/{{panel}}_gcta.h2.done", panel=GCTA_PANELS)
    output:
        done = f"{RESULTS_DIR}/{{dataset}}/13_gcta/gcta_all.done"
    resources:
        mem_mb = 1000, time = "00:05:00", cores = 1
    run:
        import os
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: gcta_all\n")
            fh.write(f"Panels: {','.join(GCTA_PANELS)}\n")
