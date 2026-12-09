rule prune_snps:
    """Stage 3: LD pruning; produces the variant list reused by relatedness + PCA."""
    input:
        bed=f"{OUT}/qc_samples/{{dataset}}.bed",
        bim=f"{OUT}/qc_samples/{{dataset}}.bim",
        fam=f"{OUT}/qc_samples/{{dataset}}.fam",
        done=f"{OUT}/done/qc_samples_{{dataset}}.done",
    output:
        prune_in=f"{OUT}/pruned/{{dataset}}.prune.in",
        prune_out=f"{OUT}/pruned/{{dataset}}.prune.out",
        summary=f"{OUT}/pruned/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/prune_{{dataset}}.done"),
    params:
        bfile_in=f"{OUT}/qc_samples/{{dataset}}",
        out_prefix=f"{OUT}/pruned/{{dataset}}",
        window_kb=lambda wc: _dataset_analysis(wc.dataset, "pruning")["window_kb"],
        step=lambda wc: _dataset_analysis(wc.dataset, "pruning")["step"],
        r2=lambda wc: _dataset_analysis(wc.dataset, "pruning")["r2"],
    shell:
        '"{PYTHON}" scripts/prune_snps.py '
        '--bfile "{params.bfile_in}" --window-kb {params.window_kb} --step {params.step} --r2 {params.r2} '
        '--plink "{PLINK}" --out "{params.out_prefix}" --summary-json "{output.summary}"'
