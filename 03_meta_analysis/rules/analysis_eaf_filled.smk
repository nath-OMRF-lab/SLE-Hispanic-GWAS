def _analysis_eaf_filled_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _analysis_eaf_filled_target_cfg(wc):
    return CFG["targets"][_analysis_eaf_filled_target_key(wc)]


def _analysis_eaf_filled_input(wc):
    target = _analysis_eaf_filled_target_cfg(wc)

    panel_files = []
    populations = {
        CFG["datasets"][d]["ref_panel_population"]
        for d in target["datasets"]
        if CFG["datasets"][d]["eaf_from_ref_panel"]
    }
    for pop in populations:
        panel = str(CFG["population_panels"][pop])
        panel_files += [panel + ".bed", panel + ".bim", panel + ".fam"]

    return {
        "analysis_harmonize_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "analysis_harmonize.done"
        ).as_posix(),
        "panel_files": panel_files,
    }


rule analysis_eaf_filled:
    """Fill missing EAF from each opted-in dataset's population reference panel, for the analysis SNP subset."""
    input:
        unpack(_analysis_eaf_filled_input),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "analysis_eaf_filled.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "analysis_eaf_filled.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "fill_missing_eaf_analysis.py"),
        target_key=_analysis_eaf_filled_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
