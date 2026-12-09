def _axis_harmonize_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _axis_harmonize_target_cfg(wc):
    return CFG["targets"][_axis_harmonize_target_key(wc)]


def _axis_harmonize_input(wc):
    panel = str(_axis_harmonize_target_cfg(wc)["reference_panel"])
    return {
        "axis_snp_subset_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "axis_snp_subset.done"
        ).as_posix(),
        "bed": panel + ".bed",
        "bim": panel + ".bim",
        "fam": panel + ".fam",
    }


rule axis_harmonize:
    """Harmonize each dataset's axis-SNP subset against the target's reference panel (METAL-style 4-way allele check)."""
    input:
        unpack(_axis_harmonize_input),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "axis_harmonize.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "axis_harmonize.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "harmonize_axis_snps.py"),
        target_key=_axis_harmonize_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
