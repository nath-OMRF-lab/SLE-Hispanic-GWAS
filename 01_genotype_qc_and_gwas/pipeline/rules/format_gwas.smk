rule format_gwas:
    """Stage 8b: join in A2, reorder columns, sort by CHR/BP, and write a tab-separated GWAS results file."""
    input:
        assoc=f"{OUT}/gwas/{{dataset}}.assoc.logistic",
        bim=f"{OUT}/qc_final/{{dataset}}.bim",
        done=f"{OUT}/done/gwas_{{dataset}}.done",
    output:
        tsv=f"{OUT}/gwas/{{dataset}}.tsv",
        done=touch(f"{OUT}/done/format_gwas_{{dataset}}.done"),
    shell:
        '"{PYTHON}" scripts/format_gwas.py '
        '--assoc "{input.assoc}" --bim "{input.bim}" --out-tsv "{output.tsv}"'


def _freq_inputs(wc):
    """qc_final bfile always (kept as a fallback/reference even in pfile
    mode); pfile mode also needs the dosage pgen itself + the relatedness
    keep-list, matching exactly what the GWAS rule's own pfile branch uses
    (see rules/gwas.smk's _gwas_inputs)."""
    files = {
        "bed": f"{OUT}/qc_final/{{dataset}}.bed".format(dataset=wc.dataset),
        "bim": f"{OUT}/qc_final/{{dataset}}.bim".format(dataset=wc.dataset),
        "fam": f"{OUT}/qc_final/{{dataset}}.fam".format(dataset=wc.dataset),
    }
    pfile = _dataset_pfile(wc.dataset)
    if pfile:
        files.update(
            pgen=pfile + ".pgen",
            pvar=pfile + ".pvar",
            psam=pfile + ".psam",
            keep=f"{OUT}/relatedness/{{dataset}}.fam".format(dataset=wc.dataset),
        )
    return files


def _freq_cmd(wc):
    pfile = _dataset_pfile(wc.dataset)
    out_prefix = f"{OUT}/gwas/{wc.dataset}.freq"
    if pfile:
        # Case/control frequency computed directly from the dosage pfile,
        # not the hard-call qc_final bfile -- see scripts/freq_case_control_pfile.py's
        # docstring for why: most (and the most significant) variants in an
        # imputed dataset were never on the original array, so the bfile
        # path silently produces empty frequencies for exactly the variants
        # the report table exists to show (found 2026-09-03 on
        # Yuc_chr16_imputed's significant-hits table).
        keep = f"{OUT}/relatedness/{wc.dataset}.fam"
        return (
            f'"{PYTHON}" scripts/freq_case_control_pfile.py --pfile "{pfile}" --keep "{keep}" '
            f'--plink2 "{PLINK2}" --out-prefix "{out_prefix}" --out-frq-cc "{out_prefix}.frq.cc"'
        )
    bfile = f"{OUT}/qc_final/{wc.dataset}"
    return (
        # --allow-no-sex: this pipeline's .fam files carry no sex column
        # (all "ambiguous"), and plink otherwise silently zeroes out every
        # case/control frequency (NCHROBS_A/U=0) rather than computing them.
        f'"{PLINK}" --bfile "{bfile}" --allow-no-sex --freq case-control --out "{out_prefix}"'
    )


rule freq_case_control:
    """Stage 8d(i): effect-allele frequency in cases vs controls. Runs on the
    qc_final hard-call fileset for ordinary (non-imputed) datasets, or on the
    dosage pfile directly for imputed datasets (see _freq_cmd)."""
    input:
        unpack(_freq_inputs),
    output:
        frq=f"{OUT}/gwas/{{dataset}}.freq.frq.cc",
        done=touch(f"{OUT}/done/freq_case_control_{{dataset}}.done"),
    params:
        cmd=_freq_cmd,
    shell:
        "{params.cmd}"


rule sig_hits_freq_table:
    """Stage 8d(ii): SNPs with P < analysis.yaml gwas.report_pvalue_threshold,
    with the effect allele's case/control frequency attached -- feeds the
    Significant_Hits sheet in the qc_report workbook (rules/qc_report.smk)."""
    input:
        tsv=f"{OUT}/gwas/{{dataset}}.tsv",
        frq=f"{OUT}/gwas/{{dataset}}.freq.frq.cc",
        gene_loc="resources/NCBI37.3.gene.loc",
        done=f"{OUT}/done/format_gwas_{{dataset}}.done",
    output:
        tsv=f"{OUT}/gwas/{{dataset}}.sig_hits_with_freq.tsv",
        done=touch(f"{OUT}/done/sig_hits_freq_table_{{dataset}}.done"),
    params:
        max_pvalue=lambda wc: _dataset_analysis(wc.dataset, "gwas")["report_pvalue_threshold"],
    shell:
        '"{PYTHON}" scripts/build_sig_hits_freq.py '
        '--gwas-tsv "{input.tsv}" --frq-cc "{input.frq}" --gene-loc "{input.gene_loc}" '
        '--max-pvalue {params.max_pvalue} --out-tsv "{output.tsv}"'
