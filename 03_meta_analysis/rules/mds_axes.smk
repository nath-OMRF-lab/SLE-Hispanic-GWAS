def _mds_axes_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule mds_axes:
    """Compute MR-MEGA's ancestry axes (MDS) from the axis SNP set."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "axis_mrmega_input.done"),
    output:
        axes=str(CFG["project_root"] / "results" / "{target}" / "mds_axes" / "axes.tsv"),
        variance=str(CFG["project_root"] / "results" / "{target}" / "mds_axes" / "explained_variance.tsv"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "mds_axes.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "mds_axes.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "compute_mds_axes.py"),
        target_key=_mds_axes_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
