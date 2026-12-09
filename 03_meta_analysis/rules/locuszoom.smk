def _locuszoom_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule locuszoom_metal:
    """LocusZoom-ready association file for METAL's result (tab-delimited,
    sorted by chromosome/position, ref/alt as individual columns) -- same
    convention as gwassnakemake's own locuszoom step."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "pvalue_recalc_metal.done"),
    output:
        tsv=str(CFG["project_root"] / "results" / "{target}" / "locuszoom" / "metal.locuszoom.tsv"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "locuszoom_metal.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "locuszoom_metal.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "format_locuszoom.py"),
        target_key=_locuszoom_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key} --method metal'


rule locuszoom_mrmega:
    """LocusZoom-ready association file for MR-MEGA's association result --
    same convention as gwassnakemake's own locuszoom step."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "pvalue_recalc.done"),
    output:
        tsv=str(CFG["project_root"] / "results" / "{target}" / "locuszoom" / "mrmega.locuszoom.tsv"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "locuszoom_mrmega.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "locuszoom_mrmega.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "format_locuszoom.py"),
        target_key=_locuszoom_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key} --method mrmega'
