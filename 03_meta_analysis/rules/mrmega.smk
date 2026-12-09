def _mrmega_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule mrmega:
    """Run MR-MEGA's real trans-ethnic meta-regression on the analysis SNP set (--precalculated PCs from mds_axes)."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_mrmega_input.done"),
    output:
        result=str(CFG["project_root"] / "results" / "{target}" / "mrmega" / "mrmega.result"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "mrmega.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "mrmega.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "run_mrmega.py"),
        target_key=_mrmega_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
