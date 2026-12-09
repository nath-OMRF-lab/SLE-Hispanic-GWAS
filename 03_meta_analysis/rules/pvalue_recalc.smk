def _pvalue_recalc_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule pvalue_recalc:
    """Recalculate MR-MEGA's 3 p-values at full float64 precision from its chisq_*/ndf_* columns, for Manhattan plotting."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "mrmega.done"),
    output:
        result=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc" / "mrmega.recalculated.result"),
        simple=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc" / "mrmega.simple.tsv.gz"),
        simple_filtered=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc" / "mrmega.simple.p5e-3.tsv.gz"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "pvalue_recalc.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "pvalue_recalc.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "recalculate_pvalues.py"),
        target_key=_pvalue_recalc_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
