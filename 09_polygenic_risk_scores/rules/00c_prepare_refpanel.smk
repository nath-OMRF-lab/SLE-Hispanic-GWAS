"""Rule 00c — Prepare Reference Panels

The 1000G phase3 (hg19) reference panels have thousands of duplicate rsIDs
(multi-allelic sites split across multiple .bim rows sharing the same ID),
which makes PRSice-2 hard-fail during clumping ("N duplicated SNP ID
detected"). Rather than let every (target, base) PRSice run hit that error
and need a manual --extract retry, this step computes a deduplicated SNP
allow-list ONCE per distinct refpanel actually used (see
configs/analysis.yml targets.*.ancestry) and Step 01 passes it to PRSice
via --extract for every run against that panel.
"""

import sys
import os
sys.path.append("utils")
from bioconfigme import get_results_dir, get_all_targets, get_target_info, get_refpanel_prefix

RESULTS_DIR = get_results_dir()

# Distinct refpanel ancestries actually referenced by configured targets.
REFPANELS_USED = sorted({get_target_info(t)["ancestry"] for t in get_all_targets()})


rule prepare_refpanel:
    input:
        bim = lambda wc: get_refpanel_prefix(wc.ancestry) + ".bim"
    output:
        extract = f"{RESULTS_DIR}/00c_refpanel/{{ancestry}}.extract.snplist",
        done    = f"{RESULTS_DIR}/00c_refpanel/{{ancestry}}.prepare.done"
    log:
        f"{RESULTS_DIR}/log/prepare_refpanel/{{ancestry}}.log"
    resources:
        mem_mb = 16000, time = "00:15:00", cores = 1
    run:
        import datetime
        os.makedirs(os.path.dirname(output.extract), exist_ok=True)
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)

        counts = {}
        with open(input.bim) as fh:
            for line in fh:
                snp = line.split("\t", 3)[1] if "\t" in line else line.split()[1]
                counts[snp] = counts.get(snp, 0) + 1

        n_total = len(counts)
        dup = {snp for snp, c in counts.items() if c > 1}
        n_dup = len(dup)

        with open(output.extract, "w") as out:
            for snp in counts:
                if snp not in dup:
                    out.write(snp + "\n")

        with open(log[0], "w") as lf:
            lf.write(f"Reference panel: {wildcards.ancestry} ({input.bim})\n")
            lf.write(f"Total unique SNP IDs seen: {n_total:,}\n")
            lf.write(f"Duplicated SNP IDs (excluded): {n_dup:,}\n")
            lf.write(f"SNP IDs kept in extract list: {n_total - n_dup:,}\n")

        with open(output.done, "w") as fh:
            fh.write(f"DONE: prepare_refpanel for {wildcards.ancestry} at {datetime.datetime.now().isoformat()}\n")
            fh.write(f"Duplicates excluded: {n_dup:,} / {n_total:,}\n")


rule prepare_refpanel_all:
    """Aggregate Step 00c target: prepare every refpanel actually used."""
    input:
        expand(f"{RESULTS_DIR}/00c_refpanel/{{ancestry}}.prepare.done", ancestry=REFPANELS_USED)
    output:
        done = f"{RESULTS_DIR}/00c_refpanel/prepare_refpanel_all.done"
    resources:
        mem_mb = 4000, time = "00:05:00", cores = 1
    run:
        os.makedirs(os.path.dirname(output.done), exist_ok=True)
        with open(output.done, "w") as fh:
            fh.write("DONE: prepare_refpanel_all\n")
            fh.write(f"Ancestries: {','.join(REFPANELS_USED)}\n")
