def _eaf_filled_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _eaf_filled_target_cfg(wc):
    return CFG["targets"][_eaf_filled_target_key(wc)]


def _eaf_filled_input(wc):
    target = _eaf_filled_target_cfg(wc)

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
        "axis_harmonize_done": (
            CFG["project_root"] / "results" / wc.target / "done" / "axis_harmonize.done"
        ).as_posix(),
        "panel_files": panel_files,
    }


rule eaf_filled:
    """Fill missing EAF from each opted-in dataset's population reference panel."""
    input:
        unpack(_eaf_filled_input),
    output:
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "eaf_filled.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "eaf_filled.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "fill_missing_eaf.py"),
        target_key=_eaf_filled_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
