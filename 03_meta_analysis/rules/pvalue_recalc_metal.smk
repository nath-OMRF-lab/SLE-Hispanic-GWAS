def _pvalue_recalc_metal_target_key(wc):
    return CFG["output_to_target"][wc.target]


rule pvalue_recalc_metal:
    """Recalculate METAL's P-value at full float64 precision from Effect/StdErr, sorted by chr/pos."""
    input:
        str(CFG["project_root"] / "results" / "{target}" / "done" / "metal.done"),
    output:
        result=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc_metal" / "metal.recalculated.result"),
        simple=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc_metal" / "metal.simple.tsv.gz"),
        simple_filtered=str(CFG["project_root"] / "results" / "{target}" / "pvalue_recalc_metal" / "metal.simple.p5e-3.tsv.gz"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "pvalue_recalc_metal.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "pvalue_recalc_metal.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "recalculate_pvalues_metal.py"),
        target_key=_pvalue_recalc_metal_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
