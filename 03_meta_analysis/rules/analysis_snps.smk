def _analysis_snps_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _analysis_snps_target_cfg(wc):
    return CFG["targets"][_analysis_snps_target_key(wc)]


rule analysis_snps:
    """Resolve the analysis SNP set (min_studies_present or restrict_to_assoc), independent of the axis_snps chain."""
    input:
        lambda wc: [
            str(CFG["datasets"][d]["path"]) for d in _analysis_snps_target_cfg(wc)["datasets"]
        ],
    output:
        snps=str(CFG["project_root"] / "results" / "{target}" / "analysis_snps" / "analysis_snps.txt"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_snps.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "analysis_snps.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "resolve_analysis_snps.py"),
        target_key=_analysis_snps_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
