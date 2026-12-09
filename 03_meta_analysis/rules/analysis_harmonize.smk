def _analysis_harmonize_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _analysis_harmonize_target_cfg(wc):
    return CFG["targets"][_analysis_harmonize_target_key(wc)]


def _analysis_harmonize_input(wc):
    panel = str(_analysis_harmonize_target_cfg(wc)["reference_panel"])
    return {
        "analysis_snp_subset_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "analysis_snp_subset.done"
        ).as_posix(),
        "bed": panel + ".bed",
        "bim": panel + ".bim",
        "fam": panel + ".fam",
    }


rule analysis_harmonize:
    """Harmonize each dataset's analysis-SNP subset against the target's reference panel (METAL-style 4-way allele check)."""
    input:
        unpack(_analysis_harmonize_input),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_harmonize.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "analysis_harmonize.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "harmonize_analysis_snps.py"),
        target_key=_analysis_harmonize_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
