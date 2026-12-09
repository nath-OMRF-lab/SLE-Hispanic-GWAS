"""bioconfigme — centralised configuration accessor for the PRSice-2 pipeline.

API
---
    get_results_dir()               -> str
    get_all_bases()                 -> list[str]
    get_base_info(name)             -> dict
    get_all_targets()                -> list[str]
    get_target_info(name)           -> dict
    get_target_bases(name)          -> list[str]   (bases to run for this target,
                                                      self-cohort auto-excluded)
    get_base_rsid_recover_config(name) -> dict | None  (rsid_recover block, see
                                                      rules/00e_recover_rsid.smk)
    get_base_file_for_validation(name) -> str      (rsid-recovered path if
                                                      rsid_recover configured, else
                                                      data.yaml's own `file`)
    get_refpanel_prefix(ancestry)   -> str
    get_prsice_params()             -> dict
    get_prsice_paths()              -> (r_script: str, binary: str)
    get_software_module(tool)       -> str

    -- Bayesian methods (PRS-CS / PRS-CSx / LDpred2) --
    is_method_enabled(name)         -> bool
    get_enabled_methods()           -> list[str]
    get_base_ancestry(name)         -> str | None  (None = ineligible for PRS-CS/PRS-CSx)
    get_prscs_bases(target)         -> list[str]   (get_target_bases, ancestry-labelled only)
    get_prscsx_group(target)        -> list[(base, ancestry)]  (>=2 needed for a joint run)
    get_prscsx_groups(target)       -> list[dict] (named configured cross-population runs)
    get_prscs_prscsx_config()       -> dict
    get_ldpred2_config()            -> dict
    get_target_summary_manifest(target) -> list[dict(method, base, summary, done)]
"""

import os
import yaml

# Resolve project root as the parent of the directory that contains this file
# (project_root/utils/bioconfigme.py -> project_root)
_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_CONFIG_DIR = os.path.join(_PROJECT_ROOT, "configs")

# Module-level caches so YAML files are loaded at most once per process
_analysis_cache = None
_data_cache = None
_software_cache = None


# ---------------------------------------------------------------------------
# Private loaders
# ---------------------------------------------------------------------------

def _load_analysis():
    global _analysis_cache
    if _analysis_cache is None:
        path = os.path.join(_CONFIG_DIR, "analysis.yml")
        if not os.path.exists(path):
            raise FileNotFoundError(f"analysis config not found: {path}")
        with open(path, "r") as fh:
            _analysis_cache = yaml.safe_load(fh)
    return _analysis_cache


def _load_data():
    global _data_cache
    if _data_cache is None:
        path = os.path.join(_CONFIG_DIR, "data.yaml")
        if not os.path.exists(path):
            raise FileNotFoundError(f"data config not found: {path}")
        with open(path, "r") as fh:
            _data_cache = yaml.safe_load(fh)
    return _data_cache


def _load_software():
    global _software_cache
    if _software_cache is None:
        path = os.path.join(_CONFIG_DIR, "software.yml")
        if not os.path.exists(path):
            raise FileNotFoundError(f"software config not found: {path}")
        with open(path, "r") as fh:
            _software_cache = yaml.safe_load(fh)
    return _software_cache


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def get_results_dir() -> str:
    """Return the top-level results directory path."""
    return _load_analysis()["results_dir"]


def get_all_bases() -> list:
    """Return ordered list of all base (discovery) GWAS names from data.yaml."""
    return list(_load_data().get("bases", {}).keys())


def get_base_info(name: str) -> dict:
    """Return the configuration dict for a single base GWAS from data.yaml."""
    bases = _load_data().get("bases", {})
    if name not in bases:
        raise KeyError(f"Base '{name}' not found in data.yaml. Available: {list(bases.keys())}")
    return bases[name]


def get_all_targets() -> list:
    """Return ordered list of all target names from analysis.yml."""
    return list(_load_analysis().get("targets", {}).keys())


def get_target_info(name: str) -> dict:
    """Return the configuration dict for a single target from analysis.yml."""
    targets = _load_analysis().get("targets", {})
    if name not in targets:
        raise KeyError(f"Target '{name}' not found in analysis.yml. Available: {list(targets.keys())}")
    return targets[name]


def get_target_bases(name: str) -> list:
    """Return the list of base names to run PRS for, for a given target.

    Every base is excluded if the target's own name appears in that base's
    `component_cohorts` (data.yaml) — i.e. the target's individual-level
    genotypes were among the samples used to build that base GWAS, so
    scoring would be circular. component_cohorts defaults to [base_name]
    itself when not declared (covers the plain single-cohort bases, e.g.
    'lamr' implicitly has component_cohorts: [lamr]); meta-analysis bases
    (e.g. a "*_nolamr" leave-one-out METAL/MR-MEGA result) declare their
    actual constituent cohort list explicitly in data.yaml so this exclusion
    is computed correctly for them too. Anything explicitly listed in the
    target's analysis.yml `base_exclude` is excluded in addition.
    """
    info = get_target_info(name)
    explicit_exclude = {b.lower() for b in (info.get("base_exclude") or [])}
    target_lower = name.lower()

    result = []
    for b in get_all_bases():
        if b.lower() in explicit_exclude:
            continue
        component = {c.lower() for c in (get_base_info(b).get("component_cohorts") or [b])}
        if target_lower in component:
            continue
        result.append(b)
    return result


def get_base_rsid_recover_config(name: str):
    """Return the `rsid_recover` block for a base (data.yaml), or None if the
    base's own file already has usable rsIDs and doesn't need this step.

    Some raw base files (e.g. EURFIN.tsv) carry a real rsID for only a small
    fraction of rows -- not usable as-is, since PRSice/PRS-CS both need a
    SNP identifier matching the target genotypes' (and PRS-CS's own LD
    reference's) rsID scheme. `rsid_recover` configures a CHR:POS join
    against a reference SNP list (rules/00e_recover_rsid.smk /
    scripts/recover_rsid.py) that fills in an rsID column before Step 00
    validation ever sees the file; get_base_file_for_validation is what
    actually redirects Step 00 to read the recovered file instead of the
    raw one."""
    return get_base_info(name).get("rsid_recover")


def get_base_file_for_validation(name: str) -> str:
    """Path Step 00 (validate_base) should actually read for this base: the
    rsID-recovered file if `rsid_recover` is configured (see
    get_base_rsid_recover_config / rules/00e_recover_rsid.smk), otherwise
    data.yaml's own `file` unchanged."""
    if get_base_rsid_recover_config(name) is not None:
        return f"{get_results_dir()}/00e_recover_rsid/{name}.rsid_recovered.tsv"
    return get_base_info(name)["file"]


def get_refpanel_prefix(ancestry: str) -> str:
    """Return the PLINK file-prefix (workspace-relative) for a superpopulation
    reference panel, used as the PRSice --ld clumping reference."""
    cfg = _load_analysis()
    panels = cfg.get("refpanels", {}) or {}
    if ancestry not in panels:
        raise KeyError(
            f"Ancestry '{ancestry}' not found in analysis.yml refpanels. "
            f"Available: {list(panels.keys())}"
        )
    return panels[ancestry]


def get_prsice_params() -> dict:
    """Return the global prsice_params block from analysis.yml."""
    return _load_analysis().get("prsice_params", {}) or {}


def get_prsice_paths():
    """Return (prsice_r_script, prsice_binary) workspace-relative paths."""
    cfg = _load_analysis()
    return cfg["prsice_r_script"], cfg["prsice_binary"]


def get_software_module(tool: str) -> str:
    """Return the HPC module string for a given tool from software.yml."""
    sw = _load_software()
    if tool not in sw:
        raise KeyError(f"Tool '{tool}' not found in software.yml. Available: {list(sw.keys())}")
    return sw[tool]["module"]


# ---------------------------------------------------------------------------
# Bayesian methods (PRS-CS / PRS-CSx / LDpred2)
# ---------------------------------------------------------------------------

def is_method_enabled(name: str) -> bool:
    """Whether a PRS method is enabled (configs/analysis.yml `methods` block).

    Defaults to True if the method or the whole block is absent, so existing
    configs without a `methods:` section keep behaving exactly as before
    (PRSice-only)."""
    methods = _load_analysis().get("methods", {}) or {}
    entry = methods.get(name)
    if entry is None:
        return True
    return bool(entry.get("enabled", True))


def get_enabled_methods() -> list:
    """Return the list of PRS methods enabled for this run, in a fixed order."""
    return [m for m in ("prsice", "prscs", "prscsx", "ldpred2") if is_method_enabled(m)]


def get_base_ancestry(name: str):
    """Return the single-population ancestry label (AMR/EUR/EAS/AFR/SAS) for a
    base GWAS, or None if it isn't single-ancestry.

    Single-cohort bases in data.yaml carry an explicit `ancestry` field,
    returned directly. Multi-cohort meta-analysis bases (METAL/MR-MEGA)
    don't declare one directly, but some ARE still single-ancestry in
    substance — e.g. hisp_nolamr_metal's component_cohorts are
    [mex, mex123, clm], all AMR — so infer it in that case: when every
    declared component shares one ancestry, the meta-analysis result does
    too. Genuinely mixed-ancestry meta bases (e.g. hispeur_nolamr_metal =
    AMR+EUR components, or common_min5_nolamr_metal = AMR+EUR+EAS) still
    correctly return None — there's no single LD reference panel that
    matches a blend like that, which is what PRS-CS/PRS-CSx each need one
    of (see get_prscs_bases/get_prscsx_group)."""
    info = get_base_info(name)
    explicit = info.get("ancestry")
    if explicit:
        return explicit
    components = info.get("component_cohorts")
    if components:
        component_ancestries = {get_base_ancestry(c) for c in components}
        if len(component_ancestries) == 1 and None not in component_ancestries:
            return next(iter(component_ancestries))
    return None


def get_prscs_bases(target: str) -> list:
    """Bases eligible for a per-(target, base) PRS-CS run: same self-cohort
    exclusion as PRSice (get_target_bases), further restricted to bases that
    are single-ancestry, directly or by inference (see get_base_ancestry)."""
    return [b for b in get_target_bases(target) if get_base_ancestry(b)]


def get_prscsx_group(target: str) -> list:
    """Ancestry-labelled (base, ancestry) pairs to combine in one joint
    multi-ancestry PRS-CSx run for this target (self-cohort excluded, same
    set get_prscs_bases draws from). Multiple bases sharing an ancestry are
    passed to PRS-CSx as separate --sst_file/--pop entries rather than
    pre-meta-analysed — PRS-CSx explicitly supports more than one input per
    population. Callers should require len(...) >= 2 before treating this as
    a genuine joint run (a single entry is just PRS-CS).

    Excludes meta-analysis bases (anything with component_cohorts), even
    single-ancestry ones like hisp_nolamr_metal that get_prscs_bases now
    includes — combining mex+mex123+clm individually AND their own
    hisp_nolamr_metal meta-analysis in the SAME joint run would double-count
    that cohort's signal (hisp_nolamr_metal literally IS mex+mex123+clm).
    Single-ancestry meta bases are still available as their own standalone
    PRS-CS comparison row via get_prscs_bases; they just don't also get
    folded into the joint combination."""
    return [
        (b, get_base_ancestry(b)) for b in get_prscs_bases(target)
        if not get_base_info(b).get("component_cohorts")
    ]


def get_prscsx_groups(target: str) -> list:
    """Return configured named PRS-CSx groups eligible for ``target``.

    Each row has ``name``, ``label``, ``bases`` and ``pairs``. Configured
    bases are filtered through the target's valid non-overlapping base set,
    and every group must contain at least two distinct ancestry labels so a
    PRS-CSx row cannot silently represent a single-population PRS-CS model.
    When no named groups are configured, retain the legacy all-base joint run.
    """
    configured = get_prscs_prscsx_config().get("prscsx_groups") or {}
    # Explicit groups may intentionally use a single-ancestry meta-analysis
    # as one population input (for example AMR-only hisp_nolamr_metal).
    # The legacy automatic group excludes these to avoid combining a meta
    # result with its own component GWAS, but a named group can safely use
    # one when its components do not overlap another selected input.
    valid = {b for b in get_prscs_bases(target)}
    if not configured:
        pairs = get_prscsx_group(target)
        return ([{"name": "joint", "label": "joint", "bases": [b for b, _ in pairs],
                  "pairs": pairs}] if len(pairs) >= 2 else [])

    rows = []
    for name, spec in configured.items():
        bases = list(spec.get("bases") or [])
        missing = [b for b in bases if b not in valid]
        if missing:
            raise ValueError(f"PRS-CSx group '{name}' has invalid bases for target '{target}': {missing}")
        pairs = [(b, get_base_ancestry(b)) for b in bases]
        represented = []
        for base in bases:
            info = get_base_info(base)
            represented.append(set(info.get("component_cohorts") or [base]))
        overlaps = []
        for i in range(len(bases)):
            for j in range(i + 1, len(bases)):
                shared = sorted(represented[i] & represented[j])
                if shared:
                    overlaps.append(f"{bases[i]}/{bases[j]}: {','.join(shared)}")
        if overlaps:
            raise ValueError(
                f"PRS-CSx group '{name}' double-counts component cohorts: {overlaps}"
            )
        ancestries = {a for _, a in pairs}
        if len(pairs) < 2 or len(ancestries) < 2:
            raise ValueError(
                f"PRS-CSx group '{name}' must span >=2 ancestries; got {sorted(ancestries)}"
            )
        rows.append({"name": name, "label": spec.get("label", name),
                     "bases": bases, "pairs": pairs})
    return rows


def get_prscsx_group_by_name(target: str, name: str) -> dict:
    """Return one configured named PRS-CSx group."""
    for group in get_prscsx_groups(target):
        if group["name"] == name:
            return group
    raise KeyError(f"PRS-CSx group '{name}' not configured for target '{target}'")


def get_prscs_prscsx_config() -> dict:
    """Return the prscs_prscsx block from analysis.yml."""
    return _load_analysis().get("prscs_prscsx", {}) or {}


def get_ldpred2_config() -> dict:
    """Return the ldpred2 block from analysis.yml."""
    return _load_analysis().get("ldpred2", {}) or {}


def get_evaluation_config() -> dict:
    """Return the evaluation block from analysis.yml (scripts/evaluate_prs.R
    bootstrap/CI settings, shared by all four methods)."""
    defaults = {"n_boot": 1000, "ci_level": 0.95, "seed": 12345}
    defaults.update(_load_analysis().get("evaluation", {}) or {})
    return defaults


def get_target_summary_manifest(target: str) -> list:
    """Return one row per (method, base) run to include in this target's
    Step 02 comparison table/plot, across every enabled method
    (get_enabled_methods). Each row is a dict with keys:
        method   - "prsice" | "prscs" | "prscsx" | "ldpred2"
        base     - base name (or "joint" for the single per-target PRS-CSx run)
        summary  - path to the method's PRSice-schema .summary file
        done     - path to that run's .done marker (used as the Snakemake input)

    This is the single source of truth for both the Step 02 rule's input
    function (which needs the `done` paths) and the manifest TSV it writes
    for target_summary.R to read (which needs `method`/`base`/`summary`) —
    keeping the two from silently drifting apart.
    """
    results_dir = get_results_dir()
    rows = []

    if is_method_enabled("prsice"):
        for b in get_target_bases(target):
            label = f"{target}_vs_{b}"
            rows.append({
                "method": "prsice", "base": b,
                # Not PRSice's own native .summary (point-estimate R2 only,
                # no AUC/CI) — the evaluate_prs.R pass over its .best file
                # that rules/01_run_prsice.smk also produces, so PRSice gets
                # the same AUC+CI/R2-CI columns as the other three methods.
                "summary": f"{results_dir}/01_prsice/{label}/{label}.evaluated.summary",
                "done": f"{results_dir}/01_prsice/{label}.prsice.done",
            })

    if is_method_enabled("prscs"):
        for b in get_prscs_bases(target):
            label = f"{target}_vs_{b}"
            rows.append({
                "method": "prscs", "base": b,
                "summary": f"{results_dir}/01b_prscs/{label}/{label}.summary",
                "done": f"{results_dir}/01b_prscs/{label}.prscs.done",
            })

    if is_method_enabled("prscsx"):
        for group in get_prscsx_groups(target):
            label = f"{target}_prscsx_{group['name']}"
            rows.append({
                "method": "prscsx", "base": group["label"],
                "summary": f"{results_dir}/01c_prscsx/{label}/{label}.summary",
                "done": f"{results_dir}/01c_prscsx/{label}.prscsx.done",
            })

    if is_method_enabled("ldpred2"):
        for b in get_target_bases(target):
            label = f"{target}_vs_{b}"
            rows.append({
                "method": "ldpred2", "base": b,
                "summary": f"{results_dir}/01d_ldpred2/{label}/{label}.summary",
                "done": f"{results_dir}/01d_ldpred2/{label}.ldpred2.done",
            })

    return rows
