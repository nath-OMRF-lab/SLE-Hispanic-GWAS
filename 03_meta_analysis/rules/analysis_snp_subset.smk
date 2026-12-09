def _analysis_snp_subset_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule analysis_snp_subset:
    """Subset every dataset in a target down to the analysis SNP set, keeping all canonical columns."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_snps.done"),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_snp_subset.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "analysis_snp_subset.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "subset_analysis_snps.py"),
        target_key=_analysis_snp_subset_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
