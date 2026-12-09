rule qc_report:
    """Stage 10: Excel workbook — QC waterfall, parameters used, and a GWAS p-value-band summary."""
    input:
        qc_snps_summary=f"{OUT}/qc_snps/{{dataset}}.summary.json",
        qc_samples_summary=f"{OUT}/qc_samples/{{dataset}}.summary.json",
        pruned_summary=f"{OUT}/pruned/{{dataset}}.summary.json",
        relatedness_summary=f"{OUT}/relatedness/{{dataset}}.summary.json",
        final_qc_summary=f"{OUT}/qc_final/{{dataset}}.summary.json",
        gwas_tsv=f"{OUT}/gwas/{{dataset}}.tsv",
        manhattan_stats=f"{OUT}/manhattan/{{dataset}}.stats.json",
        sig_hits_freq=f"{OUT}/gwas/{{dataset}}.sig_hits_with_freq.tsv",
        done=f"{OUT}/done/manhattan_{{dataset}}.done",
        sig_hits_freq_done=f"{OUT}/done/sig_hits_freq_table_{{dataset}}.done",
    output:
        xlsx=f"{OUT}/report/{{dataset}}.qc_gwas_report.xlsx",
        done=touch(f"{OUT}/done/qc_report_{{dataset}}.done"),
    shell:
        '"{PYTHON}" scripts/build_qc_report.py '
        '--dataset "{wildcards.dataset}" '
        '--qc-snps-summary "{input.qc_snps_summary}" --qc-samples-summary "{input.qc_samples_summary}" '
        '--pruned-summary "{input.pruned_summary}" --relatedness-summary "{input.relatedness_summary}" '
        '--final-qc-summary "{input.final_qc_summary}" --gwas-tsv "{input.gwas_tsv}" '
        '--manhattan-stats "{input.manhattan_stats}" --sig-hits-freq-tsv "{input.sig_hits_freq}" '
        '--out-xlsx "{output.xlsx}"'
