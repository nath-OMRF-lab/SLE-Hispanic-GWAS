"""
config/config_loader.py

The single place that reads data.yaml, analysis.yaml, and software.yaml,
validates them, resolves every relative path against the project root, fills
in defaults for optional settings, and returns one plain nested dict (CFG).
No other file in this project should call yaml.safe_load on these three
files directly.

Example:
    from config_loader import load_config
    CFG = load_config()
    CFG["data"]["datasets"]["LAMR_3pc"]["bfile"]  # -> absolute path prefix
    CFG["analysis"]["snp_qc"]["maf"]                         # -> 0.01
    CFG["software"]["plink"]                                 # -> absolute path to plink.exe
"""
import os

import yaml


class ConfigError(Exception):
    """Raised when data.yaml / analysis.yaml / software.yaml fail validation."""


PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

ANALYSIS_STAGES = (
    "snp_qc", "sample_qc", "pruning", "relatedness", "pca", "gwas", "manhattan",
)

_DEFAULTS = {
    "snp_qc": {"autosomal_only": True, "geno": 0.05, "maf": 0.01, "hwe": 1e-6},
    "sample_qc": {"mind": 0.05},
    "pruning": {"window_kb": 50, "step": 5, "r2": 0.2},
    "relatedness": {"rel_cutoff": 0.125},
    "pca": {
        "num_pcs_to_compute": 20, "variance_threshold": 0.80,
        "scatter_pc_x": 1, "scatter_pc_y": 2,
        "plot_width_in": 8, "plot_height_in": 6, "plot_dpi": 300,
    },
    "gwas": {"model": "logistic", "ci": 0.95},
    "manhattan": {
        "genomewide_sig": 5e-8, "suggestive_sig": 1e-5,
        "point_size": 0.6, "width_in": 12, "height_in": 6, "dpi": 300,
    },
}


def _resolve(path):
    if path is None:
        return None
    resolved = path if os.path.isabs(path) else os.path.normpath(os.path.join(PROJECT_ROOT, path))
    # Normalize to forward slashes: on Windows, os.path.normpath/join produce
    # backslash-separated absolute paths, and rules/gwas.smk's input function
    # (unpack()) needs Snakemake's dynamic dependency matching (file2jobs) to
    # resolve its upstream producers when a dataset's intermediates don't
    # exist on disk yet. That matching silently fails to find any producing
    # rule when the output-dir portion of the pattern string contains raw
    # backslashes mixed with the rules' forward-slash-separated suffixes
    # (e.g. f"{OUT}/qc_final/{{dataset}}.bed"), so a first-time build of any
    # dataset's GWAS step raises a spurious MissingInputException instead of
    # scheduling qc_snps->...->select_pcs first. Forward slashes are valid on
    # Windows for every consumer here (os.path, PLINK, Python, R), so this
    # side-steps the bug rather than working around it per-rule.
    return resolved.replace("\\", "/")


def _load_yaml(path):
    if not os.path.exists(path):
        raise ConfigError(f"Config file not found: {path}")
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def _require(d, key, where):
    if key not in d or d[key] is None:
        raise ConfigError(f"Missing required key '{key}' in {where}")
    return d[key]


def _merge(overrides, defaults):
    merged = dict(defaults)
    if overrides:
        merged.update(overrides)
    return merged


def _validate_dataset(name, entry):
    entry = dict(entry)
    if not entry.get("bfile"):
        raise ConfigError(f"data.yaml dataset '{name}' is missing required key 'bfile'")
    entry["bfile"] = _resolve(entry["bfile"])
    entry.setdefault("label", name)
    entry.setdefault("description", "")
    entry.setdefault("overrides", None)
    entry.setdefault("pfile", None)
    for ext in (".bed", ".bim", ".fam"):
        p = entry["bfile"] + ext
        if not os.path.exists(p):
            raise ConfigError(f"data.yaml dataset '{name}': expected PLINK file not found: {p}")
    if entry.get("pfile"):
        entry["pfile"] = _resolve(entry["pfile"])
        for ext in (".pgen", ".pvar", ".psam"):
            p = entry["pfile"] + ext
            if not os.path.exists(p):
                raise ConfigError(f"data.yaml dataset '{name}': expected PLINK2 file not found: {p}")
    return entry


def _build_analysis(analysis_cfg):
    output_dir = _resolve(_require(analysis_cfg, "output_dir", "analysis.yaml"))
    targets = _require(analysis_cfg, "targets", "analysis.yaml")
    analysis = {
        "targets": targets,
        "output_dir": output_dir,
        "resources": analysis_cfg.get("resources") or {},
    }
    for stage in ANALYSIS_STAGES:
        analysis[stage] = _merge(analysis_cfg.get(stage), _DEFAULTS[stage])
    return analysis


def _dataset_analysis(entry, analysis):
    """Per-dataset view of the analysis stages, with data.yaml `overrides` applied."""
    overrides = entry.get("overrides") or {}
    return {stage: _merge(overrides.get(stage), analysis[stage]) for stage in ANALYSIS_STAGES}


def load_config(config_dir=None):
    config_dir = config_dir or os.path.join(PROJECT_ROOT, "config")

    data_cfg = _load_yaml(os.path.join(config_dir, "data.yaml"))
    analysis_cfg = _load_yaml(os.path.join(config_dir, "analysis.yaml"))
    software_cfg = _load_yaml(os.path.join(config_dir, "software.yaml"))

    raw_datasets = _require(data_cfg, "datasets", "data.yaml")
    datasets = {name: _validate_dataset(name, entry) for name, entry in raw_datasets.items()}

    analysis = _build_analysis(analysis_cfg)

    missing = [t for t in analysis["targets"] if t not in datasets]
    if missing:
        raise ConfigError(f"analysis.yaml targets not defined in data.yaml datasets: {missing}")

    for name, entry in datasets.items():
        entry["analysis"] = _dataset_analysis(entry, analysis)

    plink = _resolve(_require(software_cfg, "plink", "software.yaml"))
    rscript = _resolve(_require(software_cfg, "rscript", "software.yaml"))
    for tool_name, tool_path in (("plink", plink), ("rscript", rscript)):
        if not os.path.exists(tool_path):
            raise ConfigError(f"software.yaml '{tool_name}' not found at: {tool_path}")

    plink2 = _resolve(software_cfg.get("plink2"))
    needs_plink2 = any(entry.get("pfile") for entry in datasets.values())
    if needs_plink2:
        pfile_datasets = [n for n, e in datasets.items() if e.get("pfile")]
        if not plink2:
            raise ConfigError(
                f"software.yaml is missing 'plink2', required because data.yaml dataset(s) "
                f"{pfile_datasets} set 'pfile'"
            )
        if not os.path.exists(plink2):
            raise ConfigError(f"software.yaml 'plink2' not found at: {plink2}")

    software = {
        "plink": plink,
        "plink2": plink2,
        "rscript": rscript,
        "threads": int(software_cfg.get("threads", 4)),
    }

    return {
        "project_root": PROJECT_ROOT,
        "data": {"datasets": datasets},
        "analysis": analysis,
        "software": software,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(load_config(), indent=2, default=str))
