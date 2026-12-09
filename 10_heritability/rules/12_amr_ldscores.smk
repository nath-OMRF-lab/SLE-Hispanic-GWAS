"""Rule 12 — Standard (external reference panel) AMR LD Scores

LAMR (and the other Hispanic sub-cohorts) previously used the EUR LD score
panel for standard LDSC (target_analysis.lamr.ldscore_subdir: "euro"), a
simplification made earlier in this project because no AMR panel had been
computed. cov-LDSC's in-sample estimate for LAMR alone came back h2>1
(implausible) - LAMR alone (n=3,704 after relatedness filtering) is too
small a genotype panel for cov-LDSC's in-sample LD estimation to be precise
(see results/11_covldsc/h2/lamr_covldsc.h2.results). The next thing worth
checking is the standard external-reference-panel approach, done properly
this time with the ancestry-matched 1000G AMR panel (resources/refpanel/
g1000_amr, n=347) instead of the EUR panel.

Two steps:
  1. amr_ldscores_prep  - restrict g1000_amr to the ~1.2M HapMap3 SNPs used
     everywhere else in this project, fill in cM positions (plink --cm-map,
     the panel's own .bim ships with a placeholder cM of 0), split into
     per-chromosome bfiles. No MAF filter/relatedness filter/PCA - ordinary
     external reference panel of unrelated individuals, unlike rule 11's
     in-sample cov-LDSC panel.
  2. amr_ldscores_chr   - per-chromosome: ldsc/ldsc.py --l2 (standard, no
     --cov). Output is a single unpartitioned L2 column, so - same
     convention as rule 11 - the "_weights" dir is just a symlink to
     "_ldscores" (no baselineLD annotation model for this panel).

Once resources/ldscores/amr/{amr_ldscores,amr_weights} exist, any trait can
use this panel for standard LDSC (rule 05) just by setting
target_analysis.<trait>.ldscore_subdir: "amr" in configs/analysis.yml.
"""

import os
import sys
sys.path.append("utils")
from bioconfigme import get_results_dir, get_analysis_value, get_software_module, get_covldsc_value

RESULTS_DIR  = get_results_dir()
CHROMOSOMES  = list(range(1, 23))

AMR_BFILE        = "resources/refpanel/g1000_amr"
GENETIC_MAP_DIR  = get_covldsc_value("genetic_map_dir")   # resources/genetic_map - shared with rule 11's in-sample panel
HM3_SNPLIST      = get_analysis_value("hm3_snplist")
LD_WIND_CM       = 1.0   # standard LDSC default, same window as euro/eas panels

LDSC_SCRIPT  = get_analysis_value("ldsc_script")
PYTHON27_MOD = get_software_module("python2.7")
PLINK_MODULE = get_software_module("plink")

PREP_PREFIX  = "resources/ldscores/amr/prep/amr_hm3_cm"
PREP_CHR_DIR = "resources/ldscores/amr/prep/chr"
LDSCORES_DIR = "resources/ldscores/amr/amr_ldscores"
WEIGHTS_DIR  = "resources/ldscores/amr/amr_weights"

GENETIC_MAP_FILES = [f"{GENETIC_MAP_DIR}/genetic_map_chr{c}_combined_b37.txt" for c in CHROMOSOMES]
CHR_BEDS = [f"{PREP_CHR_DIR}/chr{c}/chr{c}.bed" for c in CHROMOSOMES]
CHR_BIMS = [f"{PREP_CHR_DIR}/chr{c}/chr{c}.bim" for c in CHROMOSOMES]
CHR_FAMS = [f"{PREP_CHR_DIR}/chr{c}/chr{c}.fam" for c in CHROMOSOMES]


rule amr_ldscores_prep:
    """Restrict the 1000G AMR panel to HM3 SNPs, fill in cM positions, split
    into per-chromosome bfiles."""
    input:
        bed = f"{AMR_BFILE}.bed",
        bim = f"{AMR_BFILE}.bim",
        fam = f"{AMR_BFILE}.fam",
        hm3_snplist = HM3_SNPLIST,
        genetic_map = GENETIC_MAP_FILES
    output:
        bed     = f"{PREP_PREFIX}.bed",
        bim     = f"{PREP_PREFIX}.bim",
        fam     = f"{PREP_PREFIX}.fam",
        chr_bed = CHR_BEDS,
        chr_bim = CHR_BIMS,
        chr_fam = CHR_FAMS,
        done    = "resources/ldscores/amr/prep/prep.done"
    log:
        f"{RESULTS_DIR}/log/amr_ldscores/prep.log"
    resources:
        mem_mb = 32000, time = "04:00:00", cores = 4
    shell:
        """
        mkdir -p $(dirname {output.done}) $(dirname {log})
        bash scripts/amr_ldscores_prep.sh \
            --bfile              {AMR_BFILE} \
            --hm3-snplist        {input.hm3_snplist} \
            --genetic-map-dir    {GENETIC_MAP_DIR} \
            --plink-module       {PLINK_MODULE} \
            --threads            {resources.cores} \
            --out-prefix         {PREP_PREFIX} \
            --out-chr-dir        {PREP_CHR_DIR} \
            --done-file          {output.done} \
            2>&1 | tee {log}
        """


rule amr_ldscores_chr:
    """Per-chromosome standard (non-cov) LD score computation for the AMR
    panel."""
    input:
        bed      = f"{PREP_CHR_DIR}/chr{{chr}}/chr{{chr}}.bed",
        bim      = f"{PREP_CHR_DIR}/chr{{chr}}/chr{{chr}}.bim",
        fam      = f"{PREP_CHR_DIR}/chr{{chr}}/chr{{chr}}.fam",
        prep_done = "resources/ldscores/amr/prep/prep.done"
    output:
        ldscore = f"{LDSCORES_DIR}/{{chr}}.l2.ldscore.gz",
        M       = f"{LDSCORES_DIR}/{{chr}}.l2.M",
        M_5_50  = f"{LDSCORES_DIR}/{{chr}}.l2.M_5_50",
        done    = f"{RESULTS_DIR}/log/amr_ldscores/{{chr}}.done"
    wildcard_constraints:
        chr = r"\d+"
    log:
        f"{RESULTS_DIR}/log/amr_ldscores/ldscore_chr{{chr}}.log"
    resources:
        mem_mb = 32000, time = "02:00:00", cores = 1
    shell:
        """
        mkdir -p $(dirname {output.done}) $(dirname {log})
        bash scripts/refpanel_ldscore_chr.sh \
            --bfile          {PREP_CHR_DIR}/chr{wildcards.chr}/chr{wildcards.chr} \
            --ld-wind-cm     {LD_WIND_CM} \
            --ldsc-script    {LDSC_SCRIPT} \
            --python-module  {PYTHON27_MOD} \
            --chr            {wildcards.chr} \
            --out-prefix     {LDSCORES_DIR}/{wildcards.chr} \
            --done-file      {output.done} \
            2>&1 | tee {log}
        """


rule amr_ldscores_ready:
    """Validate all 22 AMR chromosomes landed; symlink the *_weights dir to
    *_ldscores (single unpartitioned L2 column doubles as the regression
    weight - no baselineLD annotation model exists for this panel)."""
    input:
        expand(f"{RESULTS_DIR}/log/amr_ldscores/{{chr}}.done", chr=CHROMOSOMES)
    output:
        ready = f"{RESULTS_DIR}/log/amr_ldscores/ready.done"
    resources:
        mem_mb = 1000, time = "00:05:00", cores = 1
    run:
        import os
        if not os.path.islink(WEIGHTS_DIR) and not os.path.exists(WEIGHTS_DIR):
            os.symlink(os.path.basename(LDSCORES_DIR), WEIGHTS_DIR)
        os.makedirs(os.path.dirname(output.ready), exist_ok=True)
        with open(output.ready, "w") as fh:
            fh.write("DONE: amr_ldscores_ready\n")
            fh.write(f"Chromosomes: {len(CHROMOSOMES)}\n")
            fh.write(f"LD scores dir: {LDSCORES_DIR}\n")
            fh.write(f"Weights dir (symlink): {WEIGHTS_DIR}\n")
