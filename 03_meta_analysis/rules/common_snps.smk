def _common_snps_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _common_snps_target_cfg(wc):
    return CFG["targets"][_common_snps_target_key(wc)]


rule common_snps:
    """Select SNPs present (non-missing) across all of a target's datasets."""
    input:
        lambda wc: [
            str(CFG["datasets"][d]["path"]) for d in _common_snps_target_cfg(wc)["datasets"]
        ],
    output:
        snps=str(CFG["project_root"] / "results" / "{target}" / "common_snps" / "common_snps.txt"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "common_snps.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "common_snps.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "select_common_snps.py"),
        target_key=_common_snps_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
