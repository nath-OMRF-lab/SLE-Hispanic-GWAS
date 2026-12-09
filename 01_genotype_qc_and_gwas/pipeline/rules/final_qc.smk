rule final_qc:
    """Stage 5: apply the relatedness keep-list to the full marker set -> analysis-ready dataset."""
    input:
        bed=f"{OUT}/qc_samples/{{dataset}}.bed",
        bim=f"{OUT}/qc_samples/{{dataset}}.bim",
        fam=f"{OUT}/qc_samples/{{dataset}}.fam",
        keep=f"{OUT}/relatedness/{{dataset}}.fam",
        done=f"{OUT}/done/relatedness_{{dataset}}.done",
    output:
        bed=f"{OUT}/qc_final/{{dataset}}.bed",
        bim=f"{OUT}/qc_final/{{dataset}}.bim",
        fam=f"{OUT}/qc_final/{{dataset}}.fam",
        summary=f"{OUT}/qc_final/{{dataset}}.summary.json",
        done=touch(f"{OUT}/done/final_qc_{{dataset}}.done"),
    params:
        bfile_in=f"{OUT}/qc_samples/{{dataset}}",
        bfile_out=f"{OUT}/qc_final/{{dataset}}",
    shell:
        '"{PYTHON}" scripts/final_qc.py '
        '--bfile "{params.bfile_in}" --keep "{input.keep}" '
        '--plink "{PLINK}" --out "{params.bfile_out}" --summary-json "{output.summary}"'
