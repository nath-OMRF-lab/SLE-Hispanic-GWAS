def _analysis_mrmega_input_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _analysis_mrmega_input_input(wc):
    return {
        "analysis_eaf_filled_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "analysis_eaf_filled.done"
        ).as_posix(),
        "axes": (CFG["project_root"] / "results" / wc.target / "mds_axes" / "axes.tsv").as_posix(),
        "mds_axes_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "mds_axes.done"
        ).as_posix(),
    }


rule analysis_mrmega_input:
    """Format each dataset's EAF-filled analysis-SNP subset into MR-MEGA's per-study input format + precalculated-PC filelist."""
    input:
        unpack(_analysis_mrmega_input_input),
    output:
        filelist=str(CFG["project_root"] / "results" / "{target}" / "analysis_mrmega_input" / "filelist.txt"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_mrmega_input.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "analysis_mrmega_input.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "prepare_mrmega_analysis_input.py"),
        target_key=_analysis_mrmega_input_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
