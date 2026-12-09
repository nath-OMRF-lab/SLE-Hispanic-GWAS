rule select_pcs:
    """Stage 7: pick the smallest K of PCs whose cumulative variance explained exceeds the configured threshold."""
    input:
        eigenvec=f"{OUT}/pca/{{dataset}}.eigenvec",
        eigenval=f"{OUT}/pca/{{dataset}}.eigenval",
        done=f"{OUT}/done/pca_{{dataset}}.done",
    output:
        covar=f"{OUT}/pca/{{dataset}}.covariates.txt",
        summary=f"{OUT}/pca/{{dataset}}.selected_pcs.json",
        done=touch(f"{OUT}/done/select_pcs_{{dataset}}.done"),
    params:
        variance_threshold=lambda wc: _dataset_analysis(wc.dataset, "pca")["variance_threshold"],
        n_pcs_flag=lambda wc: (
            f'--n-pcs {_dataset_analysis(wc.dataset, "pca")["n_pcs"]}'
            if _dataset_analysis(wc.dataset, "pca").get("n_pcs") is not None
            else ""
        ),
    shell:
        '"{PYTHON}" scripts/select_pcs.py '
        '--eigenvec "{input.eigenvec}" --eigenval "{input.eigenval}" '
        '--variance-threshold {params.variance_threshold} {params.n_pcs_flag} '
        '--out-covar "{output.covar}" --summary-json "{output.summary}"'
