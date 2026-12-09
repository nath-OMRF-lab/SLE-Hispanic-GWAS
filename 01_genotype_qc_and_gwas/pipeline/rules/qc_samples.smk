rule qc_samples_missing:
    """Stage 2: sample-level QC by genotype missingness (--mind)."""
    input:
        bed=f"{OUT}/qc_snps/{{dataset}}.bed",
        bim=f"{OUT}/qc_snps/{{dataset}}.bim",
        fam=f"{OUT}/qc_snps/{{dataset}}.fam",
        done=f"{OUT}/done/qc_snps_{{dataset}}.done",
    output:
        bed=f"{OUT}/qc_samples/{{dataset}}.bed",
        bim=f"{OUT}/qc_samples/{{dataset}}.bim",
        fam=f"{OUT}/qc_samples/{{dataset}}.fam",
        summary=f"{OUT}/qc_samples/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/qc_samples_{{dataset}}.done"),
    params:
        bfile_in=f"{OUT}/qc_snps/{{dataset}}",
        bfile_out=f"{OUT}/qc_samples/{{dataset}}",
        mind=lambda wc: _dataset_analysis(wc.dataset, "sample_qc")["mind"],
    shell:
        '"{PYTHON}" scripts/qc_samples_missing.py '
        '--bfile "{params.bfile_in}" --mind {params.mind} '
        '--plink "{PLINK}" --out "{params.bfile_out}" --summary-json "{output.summary}"'
