def _metal_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule metal:
    """Run METAL's fixed-effect meta-analysis on the same (harmonized) analysis SNP data used for MR-MEGA."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_mrmega_input.done"),
    output:
        result=str(CFG["project_root"] / "results" / "{target}" / "metal" / "metal_output1.tbl"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "metal.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "metal.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "run_metal.py"),
        target_key=_metal_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
