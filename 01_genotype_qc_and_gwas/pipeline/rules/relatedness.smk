rule relatedness:
    """Stage 4: relatedness filtering (--rel-cutoff on pruned SNPs); writes an unrelated-sample keep-list."""
    input:
        bed=f"{OUT}/qc_samples/{{dataset}}.bed",
        bim=f"{OUT}/qc_samples/{{dataset}}.bim",
        fam=f"{OUT}/qc_samples/{{dataset}}.fam",
        prune_in=f"{OUT}/pruned/{{dataset}}.prune.in",
        done=f"{OUT}/done/prune_{{dataset}}.done",
    output:
        fam=f"{OUT}/relatedness/{{dataset}}.fam",
        summary=f"{OUT}/relatedness/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/relatedness_{{dataset}}.done"),
    params:
        bfile_in=f"{OUT}/qc_samples/{{dataset}}",
        out_prefix=f"{OUT}/relatedness/{{dataset}}",
        rel_cutoff=lambda wc: _dataset_analysis(wc.dataset, "relatedness")["rel_cutoff"],
    shell:
        '"{PYTHON}" scripts/relatedness.py '
        '--bfile "{params.bfile_in}" --extract "{input.prune_in}" --rel-cutoff {params.rel_cutoff} '
        '--plink "{PLINK}" --out "{params.out_prefix}" --summary-json "{output.summary}"'
