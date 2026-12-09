"""bioconfigme — centralised configuration accessor for the LDSC pipeline.

API
---
    get_results_dir()             -> str
    get_analysis_value(key)       -> any
    get_trait_info(name)          -> dict
    get_all_traits()              -> list[str]
    get_reference_trait()         -> str
    get_software_module(tool)     -> str
"""

import os
import yaml

# Resolve project root as the parent of the directory that contains this file
# (project_root/utils/bioconfigme.py → project_root)
_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_CONFIG_DIR   = os.path.join(_PROJECT_ROOT, "configs")

# Module-level caches so YAML files are loaded at most once per process
_analysis_cache  = None
_data_cache      = None
_software_cache  = None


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


def get_analysis_value(key: str):
    """Return analysis value by key, with backward-compatible fallbacks."""
    cfg = _load_analysis()

    if key in cfg:
        return cfg[key]

    # Backward-compatible aliases
    aliases = {
        "ld_scores_dir": "ld_scores_main_dir",
    }
    if key in aliases and aliases[key] in cfg:
        return cfg[aliases[key]]

    # Derive per-trait h2 params from target_analysis if needed
    if key == "ldsc_h2":
        ta = cfg.get("target_analysis", {}) or {}
        for trait_name in ta:
            trait_cfg = ta.get(trait_name, {}) or {}
            if "ldsc_h2" in trait_cfg:
                return trait_cfg["ldsc_h2"]

    # Derive hm3 snplist path from common resources layouts if needed
    if key == "hm3_snplist":
        candidates = [
            os.path.join(_PROJECT_ROOT, "resources", "ldscores", "euro", "w_hm3.snplist"),
            os.path.join(_PROJECT_ROOT, "resources", "ldscores", "eur", "w_hm3.snplist"),
            os.path.join(_PROJECT_ROOT, "resources", "w_hm3.snplist"),
        ]
        for path in candidates:
            if os.path.exists(path):
                return os.path.relpath(path, _PROJECT_ROOT)

    raise KeyError(f"Key '{key}' not found in analysis.yml")


def get_trait_info(name: str) -> dict:
    """Return the configuration dict for a single trait from data.yaml."""
    traits = _load_data().get("traits", {})
    if name not in traits:
        raise KeyError(f"Trait '{name}' not found in data.yaml. Available: {list(traits.keys())}")
    return traits[name]


def get_all_traits() -> list:
    """Return ordered list of all trait names from data.yaml."""
    return list(_load_data().get("traits", {}).keys())


def get_reference_trait() -> str:
    """Return the reference trait used for harmonization.

    Priority:
      1) analysis.yml: reference_trait
      2) first key under analysis.yml: target_analysis
      3) first key under data.yaml: traits
    """
    cfg = _load_analysis()

    if "reference_trait" in cfg and cfg["reference_trait"]:
        return cfg["reference_trait"]

    target_analysis = cfg.get("target_analysis", {}) or {}
    if len(target_analysis) > 0:
        return next(iter(target_analysis.keys()))

    traits = _load_data().get("traits", {}) or {}
    if len(traits) > 0:
        return next(iter(traits.keys()))

    raise KeyError("Could not determine reference trait from analysis.yml or data.yaml")


def get_software_module(tool: str) -> str:
    """Return the HPC module string for a given tool from software.yml."""
    sw = _load_software()
    if tool not in sw:
        raise KeyError(f"Tool '{tool}' not found in software.yml. Available: {list(sw.keys())}")
    return sw[tool]["module"]


def get_trait_target_analysis(name: str) -> dict:
    """Return per-trait target_analysis config block from analysis.yml."""
    cfg = _load_analysis()
    ta = cfg.get("target_analysis", {}) or {}
    if name not in ta:
        raise KeyError(f"Trait '{name}' not found in analysis.yml target_analysis")
    return ta[name]


def get_trait_ldscore_dir(name: str) -> str:
    """Return the LD score directory for a trait based on target_analysis.ldscore_subdir.

    The returned path is workspace-relative so Snakemake can use it directly.
    """
    ta = get_trait_target_analysis(name)
    subdir = ta.get("ldscore_subdir", "")
    if not subdir:
        raise KeyError(f"Trait '{name}' missing ldscore_subdir in analysis.yml")

    aliases = {
        "eur": ["eur", "euro"],
        "euro": ["euro", "eur"],
    }
    subdirs = aliases.get(subdir, [subdir])

    candidates = []
    for sd in subdirs:
        candidates.append(os.path.join("resources", "ldscores", sd, f"{sd}_ldscores"))
        candidates.append(os.path.join("resources", "ld_scores", sd, f"{sd}_ldscores"))

    for c in candidates:
        if os.path.isdir(os.path.join(_PROJECT_ROOT, c)):
            return c.replace(os.sep, "/")

    raise FileNotFoundError(
        f"LD score directory not found for trait '{name}' (ldscore_subdir='{subdir}'). "
        f"Checked: {candidates}"
    )


def get_trait_ldscore_weights_dir(name: str) -> str:
    """Return the LD score REGRESSION WEIGHTS directory for a trait.

    LDSC's --w-ld-chr must be a single-column LD score (one value per SNP).
    The directories returned by get_trait_ldscore_dir() (e.g. euro_ldscores)
    are the multi-annotation reference panel used for --ref-ld-chr (e.g. the
    baseline-LD model with ~90 annotation columns) and are NOT valid as
    regression weights — LDSC raises "--w-ld may only have one LD Score
    column." if you pass them there. The sibling "*_weights" directory
    (e.g. euro_weights) holds the correct single-column LD scores.
    """
    ta = get_trait_target_analysis(name)
    subdir = ta.get("ldscore_subdir", "")
    if not subdir:
        raise KeyError(f"Trait '{name}' missing ldscore_subdir in analysis.yml")

    aliases = {
        "eur": ["eur", "euro"],
        "euro": ["euro", "eur"],
    }
    subdirs = aliases.get(subdir, [subdir])

    candidates = []
    for sd in subdirs:
        candidates.append(os.path.join("resources", "ldscores", sd, f"{sd}_weights"))
        candidates.append(os.path.join("resources", "ld_scores", sd, f"{sd}_weights"))

    for c in candidates:
        if os.path.isdir(os.path.join(_PROJECT_ROOT, c)):
            return c.replace(os.sep, "/")

    raise FileNotFoundError(
        f"LD score weights directory not found for trait '{name}' (ldscore_subdir='{subdir}'). "
        f"Checked: {candidates}"
    )


def get_popcorn_value(key: str):
    """Return a value from analysis.yml's `popcorn` block."""
    cfg = _load_analysis()
    popcorn_cfg = cfg.get("popcorn", {}) or {}
    if key not in popcorn_cfg:
        raise KeyError(f"Key '{key}' not found in analysis.yml popcorn block")
    return popcorn_cfg[key]


def get_popcorn_analyses() -> list:
    """Return the list of Popcorn analysis entries from analysis.yml.

    Each entry has trait_a/panel_a and, for pairwise (transethnic rg) runs,
    trait_b/panel_b as well.
    """
    cfg = _load_analysis()
    return cfg.get("popcorn_analyses", []) or []


def get_popcorn_refpanel_bfile(panel: str) -> str:
    """Return the plink bfile prefix (no extension) for a Popcorn reference panel.

    Two sources, checked in order:
      1. popcorn.custom_panels[panel] in analysis.yml - an explicit bfile
         prefix, for panels that aren't a 1000G population (e.g. an
         in-sample cohort panel reused from the cov-LDSC prep, rule 11).
      2. resources/refpanel/g1000_<panel>.{bed,bim,fam} under
         popcorn.refpanel_dir (the standard 1000G panels).
    """
    cfg = _load_analysis()
    custom_panels = (cfg.get("popcorn", {}) or {}).get("custom_panels", {}) or {}
    if panel in custom_panels:
        prefix = custom_panels[panel]
    else:
        refpanel_dir = get_popcorn_value("refpanel_dir")
        prefix = os.path.join(refpanel_dir, f"g1000_{panel.lower()}")
    for ext in (".bed", ".bim", ".fam"):
        full = os.path.join(_PROJECT_ROOT, prefix + ext)
        if not os.path.exists(full):
            raise FileNotFoundError(f"Popcorn reference panel file not found: {full}")
    return prefix


def get_gcta_value(key: str):
    """Return a shared/default value from analysis.yml's `gcta_defaults` block."""
    cfg = _load_analysis()
    gcta_cfg = cfg.get("gcta_defaults", {}) or {}
    if key not in gcta_cfg:
        raise KeyError(f"Key '{key}' not found in analysis.yml gcta_defaults block")
    return gcta_cfg[key]


def get_gcta_panels() -> list:
    """Return ordered list of GCTA GREML panel names (analysis.yml: gcta_panels)."""
    cfg = _load_analysis()
    return list((cfg.get("gcta_panels", {}) or {}).keys())


def get_gcta_panel_value(panel: str, key: str):
    """Return a per-panel GCTA config value, falling back to gcta_defaults.

    Panel-specific keys (genotypes_bfile, pca_eigenvec, target_trait) live in
    gcta_panels.<panel>; shared keys (hm3_snplist, threads, ...) live once in
    gcta_defaults and apply to every panel unless overridden per-panel.
    """
    cfg = _load_analysis()
    panels = cfg.get("gcta_panels", {}) or {}
    if panel not in panels:
        raise KeyError(f"Panel '{panel}' not found in analysis.yml gcta_panels")
    panel_cfg = panels[panel] or {}
    if key in panel_cfg:
        return panel_cfg[key]
    return get_gcta_value(key)


def get_pearson_traits() -> list:
    """Return the list of trait names for the all-to-all Pearson correlation."""
    cfg = _load_analysis()
    return cfg.get("pearson_traits", []) or []


def get_covldsc_value(key: str):
    """Return a shared/default value from analysis.yml's `covldsc_defaults` block."""
    cfg = _load_analysis()
    covldsc_cfg = cfg.get("covldsc_defaults", {}) or {}
    if key not in covldsc_cfg:
        raise KeyError(f"Key '{key}' not found in analysis.yml covldsc_defaults block")
    return covldsc_cfg[key]


def get_covldsc_panels() -> list:
    """Return ordered list of in-sample cov-LDSC panel names (analysis.yml: covldsc_panels)."""
    cfg = _load_analysis()
    return list((cfg.get("covldsc_panels", {}) or {}).keys())


def get_covldsc_panel_value(panel: str, key: str):
    """Return a per-panel cov-LDSC config value, falling back to covldsc_defaults.

    Panel-specific keys (e.g. genotypes_bfile) live in covldsc_panels.<panel>;
    shared keys (maf, n_pcs, genetic_map_dir, ...) live once in covldsc_defaults
    and apply to every panel unless overridden per-panel.
    """
    cfg = _load_analysis()
    panels = cfg.get("covldsc_panels", {}) or {}
    if panel not in panels:
        raise KeyError(f"Panel '{panel}' not found in analysis.yml covldsc_panels")
    panel_cfg = panels[panel] or {}
    if key in panel_cfg:
        return panel_cfg[key]
    return get_covldsc_value(key)


def get_trait_hm3_snplist(name: str) -> str:
    """Return HM3 SNP list path for a trait based on target_analysis.ldscore_subdir.

    The returned path is workspace-relative so Snakemake can use it directly.
    """
    ta = get_trait_target_analysis(name)
    subdir = ta.get("ldscore_subdir", "")
    if not subdir:
        raise KeyError(
            f"Trait '{name}' has no ldscore_subdir in analysis.yml target_analysis. "
            "Use rule 00c for no-ldscore workflows."
        )

    subdir_aliases = {
        "eur": ["eur", "euro"],
        "euro": ["euro", "eur"],
    }
    subdir_candidates = subdir_aliases.get(subdir, [subdir])

    candidates = []
    for sd in subdir_candidates:
        candidates.append(os.path.join(_PROJECT_ROOT, "resources", "ldscores", sd, "w_hm3.snplist"))
        candidates.append(os.path.join(_PROJECT_ROOT, "resources", "ld_scores", sd, "w_hm3.snplist"))
    for path in candidates:
        if os.path.exists(path):
            return os.path.relpath(path, _PROJECT_ROOT)

    raise FileNotFoundError(
        f"HM3 SNP list not found for trait '{name}' (ldscore_subdir='{subdir}'). "
        f"Checked: {candidates}. Use rule 00c when no ldscore snplist is available."
    )
