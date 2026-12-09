# Article copy: every article target builds its axis SNP set with the `common` filter only. The rules for the
# optional assoc / maf / ld_prune filters of the full mrmegask pipeline are not included here.
_AXIS_SNPS_CHAIN = [
    ("common", "common_snps"),
    ("assoc", "assoc_snps"),
    ("maf", "maf_filtered"),
    ("ld_prune", "ld_pruned"),
]


def _axis_snps_target_key(wc):
    return CFG["output_to_target"][wc.target]


def _axis_snps_target_cfg(wc):
    return CFG["targets"][_axis_snps_target_key(wc)]


def _axis_snps_last_enabled_step(wc):
    axis_filters = _axis_snps_target_cfg(wc)["filters"]["axis_snps"]
    enabled = [step for key, step in _AXIS_SNPS_CHAIN if axis_filters.get(key)]
    return enabled[-1] if enabled else None


def _axis_snps_input(wc):
    step = _axis_snps_last_enabled_step(wc)
    if step is None:
        return []
    return [(CFG["project_root"] / "results" / wc.target / "done" / f"{step}.done").as_posix()]


rule axis_snps:
    """Finalize the axis SNP set: output of the last enabled filter in common -> assoc -> maf -> ld_prune."""
    input:
        _axis_snps_input,
    output:
        snps=str(CFG["project_root"] / "results" / "{target}" / "axis_snps" / "axis_snps.txt"),
        done=str(CFG["project_root"] / "results" / "{target}" / "done" / "axis_snps.done"),
    log:
        str(CFG["project_root"] / "results" / "{target}" / "logs" / "axis_snps.log"),
    params:
        python=CFG["software"]["python"],
        script=str(CFG["project_root"] / "scripts" / "resolve_axis_snps.py"),
        target_key=_axis_snps_target_key,
    shell:
        '"{params.python}" "{params.script}" --target {params.target_key}'
