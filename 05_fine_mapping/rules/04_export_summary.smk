rule export_summary_table:
    """One Excel workbook across every locus: Overview, Credible_Sets
    (per-CS, per-population stats), Credible_Set_SNPs (per-member-SNP)."""
    input:
        expand(f"{RESULTS_DIR}/{{locus}}/susiex/susiex.done", locus=LOCUS_NAMES),
        gene_annotation=GENE_ANNOTATION,
    output:
        xlsx=f"{RESULTS_DIR}/summary/susiex_summary.xlsx",
    params:
        loci=LOCUS_NAMES,
        results_dir=RESULTS_DIR,
    log:
        f"{RESULTS_DIR}/log/export_summary_table.log",
    resources:
        mem_mb=DEFAULT_RES.get("mem_mb", 65536),
        time="00:15:00",
        cores=1,
    shell:
        """
        module load python/3.10.2 2>/dev/null || true  # cluster module (article run)
        export PYTHONNOUSERSITE=1
        python scripts/export_summary_table.py \
          --loci {params.loci} \
          --results-dir {params.results_dir} \
          --gene-annotation {input.gene_annotation} \
          --out-xlsx {output.xlsx} \
          > {log} 2>&1
        """
