rule pca:
    """Stage 6: PCA on the final QC'd dataset, restricted to the LD-pruned variant list."""
    input:
        bed=f"{OUT}/qc_final/{{dataset}}.bed",
        bim=f"{OUT}/qc_final/{{dataset}}.bim",
        fam=f"{OUT}/qc_final/{{dataset}}.fam",
        prune_in=f"{OUT}/pruned/{{dataset}}.prune.in",
        done=f"{OUT}/done/final_qc_{{dataset}}.done",
    output:
        eigenvec=f"{OUT}/pca/{{dataset}}.eigenvec",
        eigenval=f"{OUT}/pca/{{dataset}}.eigenval",
        summary=f"{OUT}/pca/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/pca_{{dataset}}.done"),
    params:
        bfile_in=f"{OUT}/qc_final/{{dataset}}",
        tmp_prefix=f"{OUT}/tmp/{{dataset}}.pca_pruned",
        out_prefix=f"{OUT}/pca/{{dataset}}",
        num_pcs=lambda wc: _dataset_analysis(wc.dataset, "pca")["num_pcs_to_compute"],
    shell:
        '"{PYTHON}" scripts/run_pca.py '
        '--bfile "{params.bfile_in}" --extract "{input.prune_in}" --num-pcs {params.num_pcs} '
        '--plink "{PLINK}" --tmp-prefix "{params.tmp_prefix}" --out "{params.out_prefix}" '
        '--summary-json "{output.summary}"'
