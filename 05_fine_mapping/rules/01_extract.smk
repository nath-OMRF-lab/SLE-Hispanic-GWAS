rule extract_sumstats:
    """Per (population, locus): pull the locus window out of the raw GWAS
    file, standardized to SNP CHR BP A1 A2 P BETA SE."""
    input:
        gwas=lambda wc: POPULATIONS[wc.population]["gwas"],
    output:
        tsv=f"{RESULTS_DIR}/{{locus}}/sumstats/{{population}}.tsv",
        done=f"{RESULTS_DIR}/{{locus}}/sumstats/{{population}}.done",
    params:
        chrom=lambda wc: locus_window(wc.locus)[0],
        start=lambda wc: locus_window(wc.locus)[1],
        end=lambda wc: locus_window(wc.locus)[2],
    log:
        f"{RESULTS_DIR}/log/extract_sumstats_{{locus}}_{{population}}.log",
    resources:
        mem_mb=DEFAULT_RES.get("mem_mb", 65536),
        time=DEFAULT_RES.get("time", "04:00:00"),
        cores=2,
    shell:
        """
        module load python/3.10.2 2>/dev/null || true  # cluster module (article run)
        python scripts/extract_locus_sumstats.py \
          --population {wildcards.population} \
          --gwas {input.gwas} \
          --chrom {params.chrom} \
          --start {params.start} \
          --end {params.end} \
          --out-tsv {output.tsv} \
          --done-file {output.done} \
          > {log} 2>&1
        """


rule extract_refpanel:
    """Per (population, locus): plink2-slice that population's 1000G panel
    to the locus window, for SuSiEx's --ref_file input."""
    input:
        bed=lambda wc: POPULATIONS[wc.population]["refpanel"] + ".bed",
        bim=lambda wc: POPULATIONS[wc.population]["refpanel"] + ".bim",
        fam=lambda wc: POPULATIONS[wc.population]["refpanel"] + ".fam",
    output:
        bed=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}.bed",
        bim=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}.bim",
        fam=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}.fam",
        diag=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}_diagnostics.json",
        done=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}.done",
    params:
        ref_prefix=lambda wc: POPULATIONS[wc.population]["refpanel"],
        chrom=lambda wc: locus_window(wc.locus)[0],
        start=lambda wc: locus_window(wc.locus)[1],
        end=lambda wc: locus_window(wc.locus)[2],
        out_prefix=f"{RESULTS_DIR}/{{locus}}/refpanel/{{population}}",
    log:
        f"{RESULTS_DIR}/log/extract_refpanel_{{locus}}_{{population}}.log",
    resources:
        mem_mb=DEFAULT_RES.get("mem_mb", 65536),
        time=DEFAULT_RES.get("time", "04:00:00"),
        cores=2,
    shell:
        """
        module load plink2/2.00a3.3lm 2>/dev/null || true  # cluster module (article run)
        python scripts/extract_refpanel_locus.py \
          --ref-prefix {params.ref_prefix} \
          --chrom {params.chrom} \
          --start {params.start} \
          --end {params.end} \
          --out-prefix {params.out_prefix} \
          --diag-json {output.diag} \
          --done-file {output.done} \
          > {log} 2>&1
        """
