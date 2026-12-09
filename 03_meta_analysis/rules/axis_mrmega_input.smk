def _axis_mrmega_input_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule axis_mrmega_input:
    """Format each dataset's EAF-filled axis-SNP subset into MR-MEGA's per-study input format + filelist."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "eaf_filled.done"),
    output:
        filelist=str(CFG["project_root"] / "results" / "{target}" / "axis_mrmega_input" / "filelist.txt"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "axis_mrmega_input.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "axis_mrmega_input.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "prepare_mrmega_axis_input.py"),
        target_key=_axis_mrmega_input_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
