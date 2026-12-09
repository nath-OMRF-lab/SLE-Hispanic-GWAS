import csv

configfile: "configs/analysis.yml"

results_dir = config.get("results_dir", "results")
targets_cfg = config.get("targets", {})

if not targets_cfg:
    raise ValueError("No targets found in configs/analysis.yml under 'targets'")


def _clean_int(value):
    if value is None:
        return None
    s = str(value).strip()
    if s == "":
        return None
    return int(s)


def _read_regions(path):
    regions = []
    with open(path, "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Regions file has no header: {path}")

        names = {name.lower(): name for name in reader.fieldnames}
        chr_key = names.get("chr") or names.get("chrom")
        start_key = names.get("start")
        end_key = names.get("end")

        if chr_key is None:
            raise ValueError(f"Regions file must contain 'chr' column: {path}")

        for idx, row in enumerate(reader, start=1):
            chr_val = str(row.get(chr_key, "")).strip()
            if chr_val == "":
                continue
            start = _clean_int(row.get(start_key) if start_key else None)
            end = _clean_int(row.get(end_key) if end_key else None)
            regions.append(
                {
                    "id": f"r{idx:04d}",
                    "chr": chr_val,
                    "start": start,
                    "end": end,
                }
            )

    if not regions:
        raise ValueError(f"No valid regions found in {path}")
    return regions


dataset_regions = {}
for dataset_name, cfg in targets_cfg.items():
    region_path = cfg.get("regions_file")
    if not region_path:
        raise ValueError(f"Target '{dataset_name}' is missing regions_file")
    dataset_regions[dataset_name] = _read_regions(region_path)


def _region_record(wildcards):
    for rec in dataset_regions[wildcards.dataset]:
        if rec["id"] == wildcards.region_id:
            return rec
    raise ValueError(
        f"Unknown region id {wildcards.region_id} for dataset {wildcards.dataset}"
    )


def _all_done():
    out = []
    for dataset_name, regions in dataset_regions.items():
        for rec in regions:
            out.append(
                f"{results_dir}/01_extract_regions/{dataset_name}/{rec['id']}.done"
            )
    return out


rule all:
    input:
        _all_done()


rule extract_region:
    input:
        gwas=lambda wc: targets_cfg[wc.dataset]["gwas_path"],
        regions=lambda wc: targets_cfg[wc.dataset]["regions_file"],
    output:
        tsv=f"{results_dir}/01_extract_regions/{{dataset}}/{{region_id}}.tsv",
        done=f"{results_dir}/01_extract_regions/{{dataset}}/{{region_id}}.done",
    params:
        chrom=lambda wc: _region_record(wc)["chr"],
        start_arg=lambda wc: (
            f"--start {_region_record(wc)['start']}"
            if _region_record(wc)["start"] is not None
            else ""
        ),
        end_arg=lambda wc: (
            f"--end {_region_record(wc)['end']}"
            if _region_record(wc)["end"] is not None
            else ""
        ),
    threads: 1
    resources:
        mem_mb=4000,
        time="00:20:00",
    log:
        f"{results_dir}/log/loci_extraction/{{dataset}}_{{region_id}}.log",
    shell:
        """
        mkdir -p $(dirname {output.tsv}) $(dirname {log})
        python scripts/extract_region.py \
            --input {input.gwas} \
            --output {output.tsv} \
            --done {output.done} \
            --chrom {params.chrom} \
            {params.start_arg} \
            {params.end_arg} \
            > {log} 2>&1
        """
