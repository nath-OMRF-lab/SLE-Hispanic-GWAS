import csv
import os

configfile: "configs/analysis.yml"

results_dir = config.get("results_dir", "results")
targets_cfg = config.get("targets", {})
refpanels_cfg = config.get("refpanels", {})

if not targets_cfg:
    raise ValueError("No targets found in configs/analysis.yml under 'targets'")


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

        names = {name.lower(): name for name in reader.fieldnames}
        chr_key = names.get("chr") or names.get("chrom")
        start_key = names.get("start")
        end_key = names.get("end")

        if chr_key is None:
            return regions

        for idx, row in enumerate(reader, start=1):
            chr_val = str(row.get(chr_key, "")).strip()
            if chr_val == "":
                continue
            regions.append(
                {
                    "id": "r{idx:04d}".format(idx=idx),
                    "chr": chr_val,
                    "start": _clean_int(row.get(start_key) if start_key else None),
                    "end": _clean_int(row.get(end_key) if end_key else None),
                }
            )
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
    if region_path:
        regions = _read_regions(region_path)

    if regions:
        return regions

    done_pattern = "{rd}/01_extract_regions/{ds}/{{region_id}}.done".format(
        rd=results_dir,
        ds=dataset_name,
    )
    region_ids = sorted(set(glob_wildcards(done_pattern).region_id))
    recovered = []
    for rid in region_ids:
        done_path = "{rd}/01_extract_regions/{ds}/{rid}.done".format(
            rd=results_dir,
            ds=dataset_name,
            rid=rid,
        )
        if os.path.exists(done_path):
            recovered.append(_read_done_region(done_path, rid))

    if recovered:
        return recovered

    raise ValueError(
        "No region rows in regions file and no step-01 done files for dataset '{ds}'".format(
            ds=dataset_name
        )
    )


dataset_regions = {}
for dataset_name, cfg in targets_cfg.items():
    if cfg.get("ref") not in refpanels_cfg:
        raise ValueError(
            "Target '{ds}' has unknown ref '{ref}'".format(
                ds=dataset_name,
                ref=cfg.get("ref"),
            )
        )
    dataset_regions[dataset_name] = _load_dataset_regions(dataset_name, cfg)


def _region_record(wildcards):
    for rec in dataset_regions[wildcards.dataset]:
        if rec["id"] == wildcards.region_id:
            return rec
    raise ValueError(
        "Unknown region id {rid} for dataset {ds}".format(
            rid=wildcards.region_id,
            ds=wildcards.dataset,
        )
    )


def _region_done_inputs(wc):
    return "{rd}/01_extract_regions/{ds}/{rid}.done".format(
        rd=results_dir,
        ds=wc.dataset,
        rid=wc.region_id,
    )


def _all_done():
    out = []
    for dataset_name, regions in dataset_regions.items():
        for rec in regions:
            out.append(
                "{rd}/02_harmonize/{ds}/{rid}.done".format(
                    rd=results_dir,
                    ds=dataset_name,
                    rid=rec["id"],
                )
            )
    return out


rule all:
    input:
        _all_done()


rule extract_ref_region:
    input:
        gwas_done=_region_done_inputs,
        bim=lambda wc: "{prefix}.bim".format(
            prefix=refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"]
        ),
    output:
        tsv="{rd}/02_ref_regions/{{dataset}}/{{region_id}}.tsv".format(rd=results_dir),
        done="{rd}/02_ref_regions/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
    params:
        chrom=lambda wc: _region_record(wc)["chr"],
        start_arg=lambda wc: (
            "--start {s}".format(s=_region_record(wc)["start"])
            if _region_record(wc)["start"] is not None
            else ""
        ),
        end_arg=lambda wc: (
            "--end {e}".format(e=_region_record(wc)["end"])
            if _region_record(wc)["end"] is not None
            else ""
        ),
    threads: 1
    resources:
        mem_mb=4000,
        time="00:20:00",
    log:
        "{rd}/log/ref_extraction/{{dataset}}_{{region_id}}.log".format(rd=results_dir),
    shell:
        """
        mkdir -p $(dirname {output.tsv}) $(dirname {log})
        python scripts/extract_ref_region.py \
            --bim {input.bim} \
            --output {output.tsv} \
            --done {output.done} \
            --chrom {params.chrom} \
            {params.start_arg} \
            {params.end_arg} \
            > {log} 2>&1
        """


rule harmonize_gwas_to_ref:
    input:
        gwas_tsv="{rd}/01_extract_regions/{{dataset}}/{{region_id}}.tsv".format(rd=results_dir),
        gwas_done="{rd}/01_extract_regions/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
        ref_tsv="{rd}/02_ref_regions/{{dataset}}/{{region_id}}.tsv".format(rd=results_dir),
        ref_done="{rd}/02_ref_regions/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
    output:
        tsv="{rd}/02_harmonize/{{dataset}}/{{region_id}}.tsv".format(rd=results_dir),
        done="{rd}/02_harmonize/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
    threads: 1
    resources:
        mem_mb=6000,
        time="00:40:00",
    log:
        "{rd}/log/harmonize/{{dataset}}_{{region_id}}.log".format(rd=results_dir),
    shell:
        """
        mkdir -p $(dirname {output.tsv}) $(dirname {log})
        python scripts/harmonize_to_ref.py \
            --gwas {input.gwas_tsv} \
            --ref {input.ref_tsv} \
            --output {output.tsv} \
            --done {output.done} \
            > {log} 2>&1
        """
