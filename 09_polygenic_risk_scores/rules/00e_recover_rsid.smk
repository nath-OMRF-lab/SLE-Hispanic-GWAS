"""Rule 00e — Recover rsIDs for bases that need it

Some raw base GWAS files (e.g. EURFIN.tsv) only carry a real rsID for a
small fraction of rows -- effectively unusable, since PRSice/PRS-CS both
need a SNP identifier matching the target genotypes' (and PRS-CS's own LD
reference's) rsID scheme, and Step 00 (validate_base) drops any row with no
SNP ID. Bases that need this declare an `rsid_recover` block in
configs/data.yaml (see utils/bioconfigme.get_base_rsid_recover_config);
Step 00 then reads the recovered file instead of the raw one (see
bioconfigme.get_base_file_for_validation).

scripts/recover_rsid.py joins on CHR:POS against a reference SNP list --
restricted to just that reference's own SNP set (e.g. PRS-CS's ~1.1M-SNP
HapMap3 panel), not a full-genome liftover against the full ~84M-variant
1000G callset. Restricting a base to the HapMap3 SNP set is already this
pipeline's own convention for LDpred2 (configs/analysis.yml
ldpred2.hm3_map) -- recovering rsIDs against that same smaller SNP set here
means ONE augmented file works for PRSice2 and PRS-CS both.
"""

import os
import sys
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_bases, get_base_info, get_base_rsid_recover_config

RESULTS_DIR = get_results_dir()
RSID_RECOVER_BASES = [b for b in get_all_bases() if get_base_rsid_recover_config(b) is not None]


rule recover_rsid:
    input:
        raw = lambda wc: get_base_info(wc.base)["file"]
    output:
        recovered = f"{RESULTS_DIR}/00e_recover_rsid/{{base}}.rsid_recovered.tsv",
        done      = f"{RESULTS_DIR}/00e_recover_rsid/{{base}}.recover.done"
    params:
        cfg      = lambda wc: get_base_rsid_recover_config(wc.base),
        chr_col  = lambda wc: get_base_info(wc.base)["chr"],
        pos_col  = lambda wc: get_base_info(wc.base)["pos"],
        a1_col   = lambda wc: get_base_info(wc.base)["A1"],
        a2_col   = lambda wc: get_base_info(wc.base)["A2"],
        report   = f"{RESULTS_DIR}/00e_recover_rsid/{{base}}.report.txt"
    log:
        f"{RESULTS_DIR}/log/recover_rsid/{{base}}.log"
    resources:
        mem_mb = 64000, time = "02:00:00", cores = 1
    run:
        import subprocess
        os.makedirs(os.path.dirname(output.recovered), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        cfg = params.cfg
        cmd = [
            "python3", "scripts/recover_rsid.py",
            "--input",       input.raw,
            "--chr-col",     params.chr_col,
            "--pos-col",     params.pos_col,
            "--a1-col",      params.a1_col,
            "--a2-col",      params.a2_col,
            "--ref-file",    cfg["ref_file"],
            "--ref-chr-col", cfg.get("ref_chr_col", "CHR"),
            "--ref-pos-col", cfg.get("ref_pos_col", "BP"),
            "--ref-snp-col", cfg.get("ref_snp_col", "SNP"),
            "--ref-a1-col",  cfg.get("ref_a1_col", "A1"),
            "--ref-a2-col",  cfg.get("ref_a2_col", "A2"),
            "--out-col",     cfg.get("out_col", "SNP_recovered"),
            "--output",      output.recovered,
            "--report",      params.report,
            "--done",        output.done,
        ]
        with open(log[0], "w") as lf:
            subprocess.run(cmd, check=True, stdout=lf, stderr=subprocess.STDOUT)


rule recover_rsid_all:
    """Aggregate Step 00e target: recover rsIDs for every base that needs it."""
    input:
        expand(f"{RESULTS_DIR}/00e_recover_rsid/{{base}}.recover.done", base=RSID_RECOVER_BASES)
    output:
        done = f"{RESULTS_DIR}/00e_recover_rsid/recover_rsid_all.done"
    resources:
        mem_mb = 2000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: recover_rsid_all\n")
            fh.write(f"Bases: {','.join(RSID_RECOVER_BASES)}\n")
