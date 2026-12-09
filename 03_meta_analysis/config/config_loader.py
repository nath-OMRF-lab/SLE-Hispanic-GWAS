"""Single place that reads, validates, and resolves data.yaml, analysis.yaml
and software.yaml into one plain CFG dict. Raises ConfigError on anything
missing or malformed. Every path in the returned CFG is an absolute
pathlib.Path, resolved once here, so downstream code never has to guess a
working directory.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Built-in defaults used when a filter is toggled on with `true` instead of
# an explicit value/mapping.
DEFAULT_ASSOC = {"pvalue": 0.05, "min_studies": 1}
DEFAULT_MAF = 0.01
DEFAULT_LD_PRUNE = {"r2": 0.2, "window": 50, "step": 5}
DEFAULT_PC_COUNT = 3  # matches MR-MEGA's own --pc default
DEFAULT_SIGNIFICANT_PVALUE_THRESHOLD = 5e-5  # used by the significant_hits step
DEFAULT_KNOWN_LOCUS_MAX_GAP_KB = 250  # used by the annotate_hits step
DEFAULT_GWS_PVALUE_THRESHOLD = 5e-8  # standard genome-wide significance, used by annotate_hits
DEFAULT_SIMPLE_EXPORT_PVALUE_THRESHOLD = 5e-3  # used by pvalue_recalc's filtered simple export
DEFAULT_DROP_AMBIGUOUS = True  # used by the harmonize steps for strand-ambiguous (A/T, C/G) SNPs
# ambiguous_strand: how the harmonize steps treat strand-ambiguous SNPs. None (default) = follow drop_ambiguous;
# "resolve_eaf" = resolve their strand by comparing the dataset's EAF with its ancestry panel (scripts/lib/harmonize.py)
AMBIGUOUS_STRAND_MODES = (None, "resolve_eaf")
DEFAULT_AMBIGUOUS_MAF_MAX = 0.4  # resolve_eaf: palindromic SNPs with MAF above this (dataset or panel) cannot be checked
DEFAULT_AMBIGUOUS_FLIP_RATE_MAX = 0.01  # resolve_eaf: ...and are dropped only for datasets whose strand-flip rate exceeds this

REQUIRED_DATASET_COLUMNS = (
    "snp_id",
    "chr",
    "pos",
    "effect_allele",
    "other_allele",
    "eaf",
    "beta",
    "se",
    "pval",
    "n",
)


class ConfigError(Exception):
    """Raised for any missing, malformed, or inconsistent config value."""


def _load_yaml(path: Path) -> dict:
    if not path.is_file():
        raise ConfigError(f"config file not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ConfigError(f"{path} must contain a YAML mapping at the top level")
    return data


def _resolve_path(value: str | Path) -> Path:
    p = Path(value)
    return p if p.is_absolute() else (PROJECT_ROOT / p).resolve()


def _require(mapping: dict, key: str, where: str) -> Any:
    if key not in mapping or mapping[key] is None:
        raise ConfigError(f"missing required key '{key}' in {where}")
    return mapping[key]


def _choice(value: Any, allowed: tuple, key: str, where: str) -> Any:
    if value not in allowed:
        raise ConfigError(f"{where}: '{key}' must be one of {[a for a in allowed if a is not None]} (or omitted), got {value!r}")
    return value


def _require_float(value: Any, key: str, where: str) -> float:
    """Coerce to float, catching PyYAML's gotcha where a bare-exponent number
    like `5e-5` (no decimal point) is parsed as the string "5e-5" instead of
    a float - write `5.0e-5` in YAML instead."""
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ConfigError(
            f"{where}: '{key}' must be a number, got {value!r} - "
            "if this looks like a float in YAML, PyYAML may have parsed it as a "
            "string (e.g. '5e-5' needs a decimal point: '5.0e-5')"
        )


def _resolve_population_panels(raw: dict) -> dict:
    raw_panels = raw.get("population_panels") or {}
    return {pop: _resolve_path(path) for pop, path in raw_panels.items()}


SAMPLE_SIZE_MODES = ("n_total", "effective_n")
DEFAULT_SAMPLE_SIZE_MODE = "n_total"


def _effective_n(cases: Any, controls: Any) -> float | None:
    """Neff = 4 / (1/cases + 1/controls) = 4*cases*controls/(cases+controls) -
    the standard case-control GWAS correction for imbalanced case:control
    ratios. None if cases/controls aren't both set to positive numbers (e.g.
    a dataset that isn't a case/control design)."""
    if not cases or not controls:
        return None
    return 4 * cases * controls / (cases + controls)


def _resolve_datasets(raw: dict, population_panels: dict, sample_size_mode: str) -> dict:
    raw_datasets = _require(raw, "datasets", "data.yaml")
    if not raw_datasets:
        raise ConfigError("data.yaml: 'datasets' must define at least one dataset")

    datasets = {}
    for name, entry in raw_datasets.items():
        where = f"data.yaml dataset '{name}'"
        path = _resolve_path(_require(entry, "path", where))
        columns = _require(entry, "columns", where)
        missing = [c for c in REQUIRED_DATASET_COLUMNS if c not in columns]
        if missing:
            raise ConfigError(f"{where}: columns missing mapping for {missing}")

        eaf_from_ref_panel = bool(entry.get("eaf_from_ref_panel", False))
        ref_panel_population = entry.get("ref_panel_population")
        if eaf_from_ref_panel:
            if not ref_panel_population:
                raise ConfigError(
                    f"{where}: eaf_from_ref_panel is true but ref_panel_population is not set"
                )
            if ref_panel_population not in population_panels:
                raise ConfigError(
                    f"{where}: ref_panel_population '{ref_panel_population}' not found in "
                    f"data.yaml population_panels (known: {list(population_panels)})"
                )

        cases = entry.get("cases")
        controls = entry.get("controls")
        n_total = entry.get("n_total")
        effective_n = _effective_n(cases, controls)

        sample_size = {"n_total": n_total, "effective_n": effective_n}[sample_size_mode]
        if sample_size is None:
            raise ConfigError(
                f"{where}: sample_size_mode is '{sample_size_mode}' but this dataset has no "
                f"usable value for it (cases={cases!r}, controls={controls!r}, n_total={n_total!r})"
            )

        datasets[name] = {
            "name": name,
            "path": path,
            "columns": columns,
            "cases": cases,
            "controls": controls,
            "n_total": n_total,
            "effective_n": effective_n,
            "sample_size": sample_size,
            "genome_build": entry.get("genome_build"),
            "ref_panel_population": ref_panel_population,
            "eaf_from_ref_panel": eaf_from_ref_panel,
        }
    return datasets


def _normalize_filter_value(value: Any, default: Any) -> Any:
    """`true` -> built-in default; explicit mapping/number -> used as-is."""
    if value is True:
        return default
    return value


def _resolve_common_filter(value: Any, num_datasets: int, where: str) -> dict | None:
    """`true` -> present (non-missing) in ALL of the target's datasets
    (min_studies = num_datasets); `{min_studies: N}` -> present in at least
    N of them; absent/false -> filter disabled."""
    if not value:
        return None
    if value is True:
        return {"min_studies": num_datasets}
    if isinstance(value, dict) and "min_studies" in value:
        return {"min_studies": value["min_studies"]}
    raise ConfigError(f"{where}: common must be `true` or a mapping with 'min_studies'")


def _resolve_axis_filters(raw_filters: dict | None, num_datasets: int, where: str) -> dict:
    raw_filters = raw_filters or {}
    return {
        "common": _resolve_common_filter(raw_filters.get("common"), num_datasets, where),
        "assoc": _normalize_filter_value(raw_filters.get("assoc"), DEFAULT_ASSOC),
        "maf": _normalize_filter_value(raw_filters.get("maf"), DEFAULT_MAF),
        "ld_prune": _normalize_filter_value(raw_filters.get("ld_prune"), DEFAULT_LD_PRUNE),
    }


def _resolve_analysis_snps(raw_filters: dict | None, where: str) -> dict | None:
    raw = (raw_filters or {}).get("analysis_snps")
    if raw is None:
        return None
    if "min_studies_present" in raw and "restrict_to_assoc" in raw:
        raise ConfigError(
            f"{where}: analysis_snps must set only one of "
            "min_studies_present / restrict_to_assoc, not both"
        )
    if "min_studies_present" in raw:
        return {"mode": "min_studies_present", "min_studies_present": raw["min_studies_present"]}
    if "restrict_to_assoc" in raw:
        return {
            "mode": "restrict_to_assoc",
            "restrict_to_assoc": _normalize_filter_value(raw["restrict_to_assoc"], DEFAULT_ASSOC),
        }
    raise ConfigError(
        f"{where}: analysis_snps must set one of min_studies_present / restrict_to_assoc"
    )


def _resolve_targets(raw: dict, datasets: dict) -> dict:
    raw_targets = _require(raw, "targets", "analysis.yaml")
    if not raw_targets:
        raise ConfigError("analysis.yaml: 'targets' must define at least one target")

    targets = {}
    for name, entry in raw_targets.items():
        where = f"analysis.yaml target '{name}'"
        target_datasets = _require(entry, "datasets", where)
        unknown = [d for d in target_datasets if d not in datasets]
        if unknown:
            raise ConfigError(f"{where}: unknown dataset(s) {unknown} (see data.yaml)")

        output_subfolder = entry.get("output_subfolder", name)
        targets[name] = {
            "name": name,
            "datasets": list(target_datasets),
            "reference_panel": _resolve_path(_require(entry, "reference_panel", where)),
            "output_dir": PROJECT_ROOT / "results" / output_subfolder,
            "drop_ambiguous": bool(entry.get("drop_ambiguous", DEFAULT_DROP_AMBIGUOUS)),
            "ambiguous_strand": _choice(entry.get("ambiguous_strand"), AMBIGUOUS_STRAND_MODES, "ambiguous_strand", where),
            "ambiguous_maf_max": _require_float(entry.get("ambiguous_maf_max", DEFAULT_AMBIGUOUS_MAF_MAX),
                                                "ambiguous_maf_max", where),
            "ambiguous_flip_rate_max": _require_float(entry.get("ambiguous_flip_rate_max", DEFAULT_AMBIGUOUS_FLIP_RATE_MAX),
                                                      "ambiguous_flip_rate_max", where),
            "pc_count": entry.get("pc_count", DEFAULT_PC_COUNT),
            "significant_pvalue_threshold": _require_float(
                entry.get("significant_pvalue_threshold", DEFAULT_SIGNIFICANT_PVALUE_THRESHOLD),
                "significant_pvalue_threshold",
                where,
            ),
            "known_locus_max_gap_kb": _require_float(
                entry.get("known_locus_max_gap_kb", DEFAULT_KNOWN_LOCUS_MAX_GAP_KB),
                "known_locus_max_gap_kb",
                where,
            ),
            "gws_pvalue_threshold": _require_float(
                entry.get("gws_pvalue_threshold", DEFAULT_GWS_PVALUE_THRESHOLD),
                "gws_pvalue_threshold",
                where,
            ),
            "simple_export_pvalue_threshold": _require_float(
                entry.get("simple_export_pvalue_threshold", DEFAULT_SIMPLE_EXPORT_PVALUE_THRESHOLD),
                "simple_export_pvalue_threshold",
                where,
            ),
            "filters": {
                "axis_snps": _resolve_axis_filters(
                    (entry.get("filters") or {}).get("axis_snps"), len(target_datasets), where
                ),
                "analysis_snps": _resolve_analysis_snps(entry.get("filters"), where),
            },
        }
    return targets


def _resolve_software(raw: dict) -> dict:
    interpreter = (raw.get("interpreter") or {}).get("python")
    python = interpreter if interpreter else sys.executable

    raw_bin = raw.get("bin") or {}
    raw_resources = raw.get("resources") or {}
    return {
        "python": python,
        "threads": raw.get("threads", 4),
        "bin": {
            "plink": _resolve_path(_require(raw_bin, "plink", "software.yaml bin")),
            "mrmega": _resolve_path(_require(raw_bin, "mrmega", "software.yaml bin")),
            "metal": _resolve_path(_require(raw_bin, "metal", "software.yaml bin")),
        },
        "resources": {
            "known_loci": _resolve_path(_require(raw_resources, "known_loci", "software.yaml resources")),
            "gene_annotation": _resolve_path(
                _require(raw_resources, "gene_annotation", "software.yaml resources")
            ),
        },
    }


def load_config(config_dir: str | Path = "config") -> dict:
    config_dir = _resolve_path(config_dir)

    data_raw = _load_yaml(config_dir / "data.yaml")
    analysis_raw = _load_yaml(config_dir / "analysis.yaml")
    software_raw = _load_yaml(config_dir / "software.yaml")

    sample_size_mode = data_raw.get("sample_size_mode", DEFAULT_SAMPLE_SIZE_MODE)
    if sample_size_mode not in SAMPLE_SIZE_MODES:
        raise ConfigError(
            f"data.yaml: 'sample_size_mode' must be one of {SAMPLE_SIZE_MODES}, "
            f"got {sample_size_mode!r}"
        )

    population_panels = _resolve_population_panels(data_raw)
    datasets = _resolve_datasets(data_raw, population_panels, sample_size_mode)
    targets = _resolve_targets(analysis_raw, datasets)
    software = _resolve_software(software_raw)

    # Snakemake rule `output:`/`log:` paths can't be resolved by a function -
    # they're plain strings templated with the `{target}` wildcard, which
    # Snakemake fills with the output folder name (results/<folder>/...).
    # This reverse index lets rules/scripts map that folder name back to the
    # target's key in analysis.yaml.
    output_to_target = {}
    for key, target in targets.items():
        folder = target["output_dir"].name
        if folder in output_to_target:
            raise ConfigError(
                f"analysis.yaml: targets '{output_to_target[folder]}' and '{key}' "
                f"both resolve to output folder '{folder}' - output_subfolder must be unique"
            )
        output_to_target[folder] = key

    return {
        "project_root": PROJECT_ROOT,
        "datasets": datasets,
        "population_panels": population_panels,
        "targets": targets,
        "output_to_target": output_to_target,
        "software": software,
        "sample_size_mode": sample_size_mode,
    }


if __name__ == "__main__":
    import json

    def _default(o):
        if isinstance(o, Path):
            return str(o)
        raise TypeError(o)

    print(json.dumps(load_config(), indent=2, default=_default))
