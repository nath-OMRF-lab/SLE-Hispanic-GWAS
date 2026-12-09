rule qc_snps:
    """Stage 1: SNP-level QC (autosomal filter, missingness, MAF, HWE)."""
    input:
        bed=lambda wc: _dataset_bfile(wc.dataset) + ".bed",
        bim=lambda wc: _dataset_bfile(wc.dataset) + ".bim",
        fam=lambda wc: _dataset_bfile(wc.dataset) + ".fam",
    output:
        bed=f"{OUT}/qc_snps/{{dataset}}.bed",
        bim=f"{OUT}/qc_snps/{{dataset}}.bim",
        fam=f"{OUT}/qc_snps/{{dataset}}.fam",
        summary=f"{OUT}/qc_snps/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/qc_snps_{{dataset}}.done"),
    params:
        bfile_in=lambda wc: _dataset_bfile(wc.dataset),
        bfile_out=f"{OUT}/qc_snps/{{dataset}}",
        geno_flag=lambda wc: _optional_flag(wc.dataset, "snp_qc", "geno"),
        maf=lambda wc: _dataset_analysis(wc.dataset, "snp_qc")["maf"],
        hwe_flag=lambda wc: _optional_flag(wc.dataset, "snp_qc", "hwe"),
        autosomal_flag=lambda wc: (
            "--autosomal-only" if _dataset_analysis(wc.dataset, "snp_qc")["autosomal_only"] else ""
        ),
    shell:
        '"{PYTHON}" scripts/qc_snps.py '
        '--bfile "{params.bfile_in}" {params.geno_flag} --maf {params.maf} {params.hwe_flag} '
        '{params.autosomal_flag} '
        '--plink "{PLINK}" --out "{params.bfile_out}" --summary-json "{output.summary}"'
