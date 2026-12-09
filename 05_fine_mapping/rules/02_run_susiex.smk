rule run_susiex:
    """Per locus: joint cross-ancestry fine-mapping combining all 3
    populations' sumstats + refpanel slices into one SuSiEx call."""
    input:
        sst=expand(f"{RESULTS_DIR}/{{{{locus}}}}/sumstats/{{population}}.done", population=POP_NAMES),
        ref=expand(f"{RESULTS_DIR}/{{{{locus}}}}/refpanel/{{population}}.done", population=POP_NAMES),
    output:
        tsv=f"{RESULTS_DIR}/{{locus}}/susiex/susiex_credible_set.tsv",
        diag=f"{RESULTS_DIR}/{{locus}}/susiex/diagnostics.json",
        done=f"{RESULTS_DIR}/{{locus}}/susiex/susiex.done",
    params:
        chrom=lambda wc: locus_window(wc.locus)[0],
        start=lambda wc: locus_window(wc.locus)[1],
        end=lambda wc: locus_window(wc.locus)[2],
        populations=",".join(POP_NAMES),
        ancestries=",".join(POPULATIONS[p]["ancestry"] for p in POP_NAMES),
        n_gwas=",".join(str(int(POPULATIONS[p]["samplesize"])) for p in POP_NAMES),
        sst_files=lambda wc: ",".join(f"{RESULTS_DIR}/{wc.locus}/sumstats/{p}.tsv" for p in POP_NAMES),
        ref_files=lambda wc: ",".join(f"{RESULTS_DIR}/{wc.locus}/refpanel/{p}" for p in POP_NAMES),
        out_dir=f"{RESULTS_DIR}/{{locus}}/susiex",
        n_sig=SUSIEX_PARAMS["n_sig"],
        level=SUSIEX_PARAMS["level"],
        maf=SUSIEX_PARAMS["maf"],
        pval_thresh=SUSIEX_PARAMS["pval_thresh"],
        keep_ambig=SUSIEX_PARAMS["keep_ambig"],
        mult_step=SUSIEX_PARAMS["mult_step"],
        threads=SUSIEX_PARAMS["threads"],
        susiex_bin=SOFTWARE["susiex_bin"],
        plink_bin=SOFTWARE["susiex_plink"],
    log:
        f"{RESULTS_DIR}/log/run_susiex_{{locus}}.log",
    resources:
        mem_mb=DEFAULT_RES.get("mem_mb", 65536),
        time=DEFAULT_RES.get("time", "04:00:00"),
        cores=SUSIEX_PARAMS["threads"],
    shell:
        """
        module load python/3.10.2 2>/dev/null || true  # cluster module (article run)
        python scripts/run_susiex.py \
          --locus {wildcards.locus} \
          --chrom {params.chrom} \
          --start {params.start} \
          --end {params.end} \
          --populations {params.populations} \
          --ancestries {params.ancestries} \
          --n-gwas {params.n_gwas} \
          --sst-files {params.sst_files} \
          --ref-files {params.ref_files} \
          --out-dir {params.out_dir} \
          --out-tsv {output.tsv} \
          --diag-json {output.diag} \
          --done-file {output.done} \
          --n-sig {params.n_sig} \
          --level {params.level} \
          --maf {params.maf} \
          --pval-thresh {params.pval_thresh} \
          --keep-ambig {params.keep_ambig} \
          --mult-step {params.mult_step} \
          --threads {params.threads} \
          --susiex-bin {params.susiex_bin} \
          --plink-bin {params.plink_bin} \
          > {log} 2>&1
        """
