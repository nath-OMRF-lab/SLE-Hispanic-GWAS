"""Step 03: GWAS summary-statistics imputation with fizi.

Per (dataset, region) the rule:
  1. Builds a fizi-formatted sumstats table from the harmonized GWAS, joined
     against the reference panel BIM so SNP ids match the reference.
  2. Runs ``fizi munge`` to produce LDSC-style ``*.sumstats.gz``.
  3. Runs ``fizi impute`` restricted to the region (--chr/--start/--stop).

Each region/dataset is its own job, so ``--jobs`` controls parallelism
across the cluster.
"""

import csv
import os

configfile: "configs/analysis.yml"

results_dir = config.get("results_dir", "results")
targets_cfg = config.get("targets", {})
refpanels_cfg = config.get("refpanels", {})
fizi_cfg = config.get("fizi", {}) or {}

if not targets_cfg:
    raise ValueError("No targets found in configs/analysis.yml under 'targets'")

DEFAULT_WINDOW = fizi_cfg.get("window_size", "250kb")
DEFAULT_BUFFER = fizi_cfg.get("buffer_size", "250kb")
DEFAULT_MIN_PROP = fizi_cfg.get("min_prop", 0.5)
DEFAULT_RIDGE = fizi_cfg.get("ridge_term", 0.1)
FIZI_MODULE = fizi_cfg.get("module", "fizi/0.7.1")


def _clean_int(value):
    if value is None:
        return None
    s = str(value).strip()
    if s == "" or s.lower() == "none":
        return None
    return int(s)


def _read_regions(path):
    regions = []
    with open(path, "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return regions
        names = {n.lower(): n for n in reader.fieldnames}
        chr_key = names.get("chr") or names.get("chrom")
        start_key = names.get("start")
        end_key = names.get("end")
        if chr_key is None:
            return regions
        for idx, row in enumerate(reader, start=1):
            chr_val = str(row.get(chr_key, "")).strip()
            if chr_val == "":
                continue
            regions.append({
                "id": "r{idx:04d}".format(idx=idx),
                "chr": chr_val,
                "start": _clean_int(row.get(start_key) if start_key else None),
                "end": _clean_int(row.get(end_key) if end_key else None),
            })
    return regions


def _read_done_region(path, region_id):
    data = {"id": region_id, "chr": None, "start": None, "end": None}
    with open(path, "r") as fh:
        for raw in fh:
            line = raw.strip()
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            k = k.strip().lower()
            v = v.strip()
            if k == "chrom":
                data["chr"] = v
            elif k == "start":
                data["start"] = _clean_int(v)
            elif k == "end":
                data["end"] = _clean_int(v)
    if data["chr"] is None:
        raise ValueError("Missing chrom in done file: {p}".format(p=path))
    return data


def _load_dataset_regions(dataset_name, cfg):
    regions = []
    region_path = cfg.get("regions_file")
    if region_path and os.path.exists(region_path):
        regions = _read_regions(region_path)
    if regions:
        return regions

    done_pattern = "{rd}/02_harmonize/{ds}/{{region_id}}.done".format(
        rd=results_dir, ds=dataset_name,
    )
    region_ids = sorted(set(glob_wildcards(done_pattern).region_id))
    recovered = []
    for rid in region_ids:
        done_path = "{rd}/02_harmonize/{ds}/{rid}.done".format(
            rd=results_dir, ds=dataset_name, rid=rid,
        )
        if os.path.exists(done_path):
            recovered.append(_read_done_region(done_path, rid))
    if recovered:
        return recovered

    raise ValueError(
        "No regions in regions_file and no step-02 done files for dataset '{ds}'".format(
            ds=dataset_name
        )
    )


dataset_regions = {}
for dataset_name, cfg in targets_cfg.items():
    if cfg.get("ref") not in refpanels_cfg:
        raise ValueError(
            "Target '{ds}' has unknown ref '{ref}'".format(
                ds=dataset_name, ref=cfg.get("ref"),
            )
        )
    if cfg.get("sample_size") is None:
        raise ValueError(
            "Target '{ds}' is missing 'sample_size' in configs/analysis.yml (required by fizi)".format(
                ds=dataset_name,
            )
        )
    dataset_regions[dataset_name] = _load_dataset_regions(dataset_name, cfg)


def _region_record(wildcards):
    for rec in dataset_regions[wildcards.dataset]:
        if rec["id"] == wildcards.region_id:
            return rec
    raise ValueError(
        "Unknown region id {rid} for dataset {ds}".format(
            rid=wildcards.region_id, ds=wildcards.dataset,
        )
    )


def _all_done():
    out = []
    for dataset_name, regions in dataset_regions.items():
        for rec in regions:
            out.append(
                "{rd}/03_impute/{ds}/{rid}.done".format(
                    rd=results_dir, ds=dataset_name, rid=rec["id"],
                )
            )
    return out


rule all:
    input:
        _all_done()


rule impute_fizi:
    input:
        harmonized="{rd}/02_harmonize/{{dataset}}/{{region_id}}.tsv".format(rd=results_dir),
        harmonized_done="{rd}/02_harmonize/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
        bim=lambda wc: "{prefix}.bim".format(
            prefix=refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"]
        ),
        bed=lambda wc: "{prefix}.bed".format(
            prefix=refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"]
        ),
        fam=lambda wc: "{prefix}.fam".format(
            prefix=refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"]
        ),
    output:
        prep_tsv="{rd}/03_impute/{{dataset}}/{{region_id}}.prep.tsv".format(rd=results_dir),
        prep_done="{rd}/03_impute/{{dataset}}/{{region_id}}.prep.done".format(rd=results_dir),
        sumstats="{rd}/03_impute/{{dataset}}/{{region_id}}.sumstats.gz".format(rd=results_dir),
        imputed="{rd}/03_impute/{{dataset}}/{{region_id}}.imputed.sumstat".format(rd=results_dir),
        done="{rd}/03_impute/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
    params:
        ref_prefix=lambda wc: refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"],
        sample_size=lambda wc: int(targets_cfg[wc.dataset]["sample_size"]),
        chrom=lambda wc: _region_record(wc)["chr"],
        start_arg=lambda wc: (
            "--start {s}".format(s=_region_record(wc)["start"])
            if _region_record(wc)["start"] is not None else ""
        ),
        stop_arg=lambda wc: (
            "--stop {e}".format(e=_region_record(wc)["end"])
            if _region_record(wc)["end"] is not None else ""
        ),
        window_size=DEFAULT_WINDOW,
        buffer_size=DEFAULT_BUFFER,
        min_prop=DEFAULT_MIN_PROP,
        ridge_term=DEFAULT_RIDGE,
        out_prefix=lambda wc: "{rd}/03_impute/{ds}/{rid}.imputed".format(
            rd=results_dir, ds=wc.dataset, rid=wc.region_id,
        ),
        munge_prefix=lambda wc: "{rd}/03_impute/{ds}/{rid}".format(
            rd=results_dir, ds=wc.dataset, rid=wc.region_id,
        ),
        fizi_module=FIZI_MODULE,
    threads: 2
    resources:
        mem_mb=131072,
        time="01:00:00",
    log:
        "{rd}/log/impute_fizi/{{dataset}}_{{region_id}}.log".format(rd=results_dir),
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.done}) $(dirname {log})

        if command -v ml >/dev/null 2>&1; then
            ml {params.fizi_module}
        else
            module load {params.fizi_module}
        fi

        python scripts/prep_fizi_input.py \
            --gwas {input.harmonized} \
            --bim {input.bim} \
            --output {output.prep_tsv} \
            --done {output.prep_done} \
            --n {params.sample_size} \
            --chrom {params.chrom} \
            > {log} 2>&1

        # Uses scripts/build_fizi_sumstats.py instead of `fizi munge`. munge
        # sanity-checks that the median signed sumstat is close to 0, which
        # is reasonable genome-wide but a poor fit for a single small
        # imputation window (~1-2Mb, tight local LD) where a non-zero
        # median beta is expected. When that check fails, munge's broad
        # try/except swallows the exception, never writes sumstats.gz, but
        # still logs "Conversion finished" and exits 0 -- the failure only
        # surfaces later as ENOENT in the impute step. See that script's
        # docstring for the full rationale (confirmed 2026-08-29).
        python scripts/build_fizi_sumstats.py \
            --prep-tsv {output.prep_tsv} \
            --output {output.sumstats} \
            >> {log} 2>&1

        # Wait for {output.sumstats} to actually appear on the shared NFS mount
        # before reading it. Observed 2026-08-29: fizi munge logs "Conversion
        # finished" and exits 0, but the .sumstats.gz file is occasionally not
        # yet visible to the very next command on this filesystem, causing
        # fizi impute to fail with ENOENT even though munge succeeded.
        for i in $(seq 1 30); do
            [ -s {output.sumstats} ] && break
            sleep 1
        done
        if [ ! -s {output.sumstats} ]; then
            echo "ERROR: {output.sumstats} did not appear within 30s after fizi munge" >> {log}
            exit 1
        fi

        # Uses scripts/fizi_impute_indels.py instead of the installed `fizi
        # impute` CLI. The CLI hardcodes clean_snps=True on every reference
        # window (bin/fizi:796 -> RefPanel.subset_by_pos), which silently
        # drops any indel reference variant (e.g. a T/TG indel) before
        # imputation ever runs, with no CLI flag to disable it and no write
        # access to patch the shared install. This driver reimplements the
        # CLI's impute() loop faithfully and monkeypatches only
        # pyfizi.check_valid_snp in-process to keep indel rows (still
        # applying the original strand-ambiguity filter to true SNPs) --
        # behaviorally identical to `fizi impute` for pure-SNP panels.
        python scripts/fizi_impute_indels.py {output.sumstats} {params.ref_prefix} \
            --chr {params.chrom} \
            {params.start_arg} \
            {params.stop_arg} \
            --window-size {params.window_size} \
            --buffer-size {params.buffer_size} \
            --min-prop {params.min_prop} \
            --ridge-term {params.ridge_term} \
            -o {params.out_prefix} \
            >> {log} 2>&1

        echo "status=ok" > {output.done}
        echo "dataset={wildcards.dataset}" >> {output.done}
        echo "region_id={wildcards.region_id}" >> {output.done}
        echo "chrom={params.chrom}" >> {output.done}
        echo "sample_size={params.sample_size}" >> {output.done}
        """
