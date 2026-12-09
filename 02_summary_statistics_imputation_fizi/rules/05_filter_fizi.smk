"""Step 05: Filter fizi-imputed sumstats and add reference allele frequencies.

Per (dataset, region):
  1. prefilter      : drop by TYPE / R2.BLUP / |Z| / palindromic alleles,
                      emit pre-filtered TSV + SNP list for plink --extract.
  2. plink --freq   : compute allele frequencies on the dataset's refpanel
                      (uses --keep-allele-order so MAF is freq of bim A1).
  3. merge          : align plink frequencies to fizi A_EFFECT / A_ALT,
                      apply MAF cutoff, write final filtered.tsv.gz.

Final columns:
    CHR SNP BP A_EFFECT A_ALT TYPE Z R2.BLUP NEFF P EAF AAF MAF NCHROBS

Thresholds and plink module are taken from configs/analysis.yml under
``fizi.filter``.
"""

import csv
import os

configfile: "configs/analysis.yml"

results_dir = config.get("results_dir", "results")
targets_cfg = config.get("targets", {})
refpanels_cfg = config.get("refpanels", {})
fizi_cfg = config.get("fizi", {}) or {}
filter_cfg = fizi_cfg.get("filter", {}) or {}

if not targets_cfg:
    raise ValueError("No targets found in configs/analysis.yml under 'targets'")

R2_MIN = float(filter_cfg.get("r2_min", 0.6))
MAF_MIN = float(filter_cfg.get("maf_min", 0.01))
Z_ABS_MAX = float(filter_cfg.get("z_abs_max", 37.0))
KEEP_OBSERVED = bool(filter_cfg.get("keep_observed", True))
DROP_PALINDROMIC = bool(filter_cfg.get("drop_palindromic", True))
PLINK_MODULE = filter_cfg.get("plink_module", "plink2/1.90b3w")


def _read_regions(path):
    regions = []
    with open(path, "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return regions
        names = {n.lower(): n for n in reader.fieldnames}
        chr_key = names.get("chr") or names.get("chrom")
        if chr_key is None:
            return regions
        for idx, row in enumerate(reader, start=1):
            chr_val = str(row.get(chr_key, "")).strip()
            if chr_val == "":
                continue
            regions.append({"id": "r{idx:04d}".format(idx=idx)})
    return regions


def _load_dataset_regions(dataset_name, cfg):
    region_path = cfg.get("regions_file")
    if region_path and os.path.exists(region_path):
        regs = _read_regions(region_path)
        if regs:
            return regs
    done_pattern = "{rd}/03_impute/{ds}/{{region_id}}.done".format(
        rd=results_dir, ds=dataset_name,
    )
    region_ids = sorted(set(glob_wildcards(done_pattern).region_id))
    return [{"id": rid} for rid in region_ids]


dataset_regions = {}
for dataset_name, cfg in targets_cfg.items():
    if cfg.get("ref") not in refpanels_cfg:
        raise ValueError(
            "Target '{ds}' references unknown refpanel '{r}'".format(
                ds=dataset_name, r=cfg.get("ref")
            )
        )
    dataset_regions[dataset_name] = _load_dataset_regions(dataset_name, cfg)


def _all_filtered():
    out = []
    for dataset_name, regions in dataset_regions.items():
        for rec in regions:
            out.append(
                "{rd}/05_filter_fizi/{ds}/{rid}.done".format(
                    rd=results_dir, ds=dataset_name, rid=rec["id"],
                )
            )
    return out


rule all:
    input:
        _all_filtered()


rule filter_fizi:
    input:
        imputed="{rd}/03_impute/{{dataset}}/{{region_id}}.imputed.sumstat".format(rd=results_dir),
        impute_done="{rd}/03_impute/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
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
        prefiltered="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.prefiltered.tsv".format(rd=results_dir),
        snplist="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.snps.txt".format(rd=results_dir),
        frq="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.frq".format(rd=results_dir),
        filtered="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.filtered.tsv.gz".format(rd=results_dir),
        summary="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.filtered.summary.tsv".format(rd=results_dir),
        done="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}.done".format(rd=results_dir),
    params:
        ref_prefix=lambda wc: refpanels_cfg[targets_cfg[wc.dataset]["ref"]]["path"],
        plink_out_prefix="{rd}/05_filter_fizi/{{dataset}}/{{region_id}}".format(rd=results_dir),
        r2_min=R2_MIN,
        maf_min=MAF_MIN,
        z_abs_max=Z_ABS_MAX,
        keep_observed_flag=("--keep-observed" if KEEP_OBSERVED else ""),
        drop_palindromic_flag=("--drop-palindromic" if DROP_PALINDROMIC else ""),
        plink_module=PLINK_MODULE,
    threads: 2
    resources:
        mem_mb=131072,
        time="04:00:00",
    log:
        "{rd}/log/filter_fizi/{{dataset}}_{{region_id}}.log".format(rd=results_dir),
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.done}) $(dirname {log})

        if command -v ml >/dev/null 2>&1; then
            ml {params.plink_module}
        else
            module load {params.plink_module}
        fi

        echo "=== Phase 1: prefilter (R2/Z/palindromic/TYPE) ===" > {log}
        python scripts/filter_fizi.py --phase prefilter \
            --imputed {input.imputed} \
            --prefiltered {output.prefiltered} \
            --snplist {output.snplist} \
            --r2-min {params.r2_min} \
            --z-abs-max {params.z_abs_max} \
            {params.keep_observed_flag} \
            {params.drop_palindromic_flag} \
            >> {log} 2>&1

        echo "=== Phase 2: plink --freq on refpanel ===" >> {log}
        plink \
            --bfile {params.ref_prefix} \
            --extract {output.snplist} \
            --keep-allele-order \
            --freq \
            --out {params.plink_out_prefix} \
            --memory 120000 \
            --threads {threads} \
            >> {log} 2>&1

        echo "=== Phase 3: merge frequencies + apply MAF filter ===" >> {log}
        python scripts/filter_fizi.py --phase merge \
            --prefiltered {output.prefiltered} \
            --frq {output.frq} \
            --output {output.filtered} \
            --summary {output.summary} \
            --maf-min {params.maf_min} \
            >> {log} 2>&1

        echo "status=ok" > {output.done}
        echo "dataset={wildcards.dataset}" >> {output.done}
        echo "region_id={wildcards.region_id}" >> {output.done}
        echo "r2_min={params.r2_min}" >> {output.done}
        echo "maf_min={params.maf_min}" >> {output.done}
        echo "z_abs_max={params.z_abs_max}" >> {output.done}
        echo "ref_prefix={params.ref_prefix}" >> {output.done}
        """
