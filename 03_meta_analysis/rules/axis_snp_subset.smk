def _axis_snp_subset_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _axis_snp_subset_target_cfg(wc):
    return CFG["targets"][_axis_snp_subset_target_key(wc)]


def _axis_snp_subset_input(wc):
    return {
        "axis_snps": (CFG["project_root"] / "results" / wc.target / "axis_snps" / "axis_snps.txt").as_posix(),
        "axis_snps_done": (CFG["project_root"] / "results" / wc.target / "done" / "axis_snps.done").as_posix(),
    }


rule axis_snp_subset:
    """Subset every dataset in a target down to the axis SNP set, keeping all canonical columns."""
    input:
        unpack(_axis_snp_subset_input),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "axis_snp_subset.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "axis_snp_subset.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "subset_axis_snps.py"),
        target_key=_axis_snp_subset_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
