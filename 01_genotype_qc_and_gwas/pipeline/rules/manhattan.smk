rule manhattan:
    """Stage 9: Manhattan plot with lambda, lambda1000, SNP count, and case/control counts in the title."""
    input:
        assoc=f"{OUT}/gwas/{{dataset}}.tsv",
        fam=f"{OUT}/qc_final/{{dataset}}.fam",
        done=f"{OUT}/done/format_gwas_{{dataset}}.done",
    output:
        png=f"{OUT}/manhattan/{{dataset}}.manhattan.png",
        stats=f"{OUT}/manhattan/{{dataset}}.stats.json",
        title=f"{OUT}/manhattan/{{dataset}}.title.txt",
        done=touch(f"{OUT}/done/manhattan_{{dataset}}.done"),
    params:
        name=lambda wc: wc.dataset,
        label=lambda wc: CFG["data"]["datasets"][wc.dataset]["label"],
        genomewide_sig=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["genomewide_sig"],
        suggestive_sig=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["suggestive_sig"],
        point_size=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["point_size"],
        width_in=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["width_in"],
        height_in=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["height_in"],
        dpi=lambda wc: _dataset_analysis(wc.dataset, "manhattan")["dpi"],
    shell:
        '"{RSCRIPT}" scripts/plot_manhattan.R '
        '--assoc "{input.assoc}" --fam "{input.fam}" '
        '--dataset-name "{params.name}" --dataset-label "{params.label}" '
        '--genomewide-sig {params.genomewide_sig} --suggestive-sig {params.suggestive_sig} '
        '--point-size {params.point_size} --width-in {params.width_in} --height-in {params.height_in} '
        '--dpi {params.dpi} --out-png "{output.png}" --out-stats-json "{output.stats}" '
        '--out-title-txt "{output.title}"'
