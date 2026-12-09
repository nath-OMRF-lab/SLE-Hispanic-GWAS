def _gwas_inputs(wc):
    """Branch the GWAS rule's inputs on whether the dataset provides a `pfile`.

    With `pfile` set, GWAS runs plink2 --glm against the dosage pgen fileset
    directly (see scripts/run_gwas.py), so it needs the pgen/pvar/psam plus
    the unrelated-sample keep-list from the relatedness stage instead of the
    hard-call qc_final bfile.
    """
    files = {
        "covar": f"{OUT}/pca/{wc.dataset}.covariates.txt",
        "done": f"{OUT}/done/select_pcs_{wc.dataset}.done",
    }
    pfile = _dataset_pfile(wc.dataset)
    if pfile:
        files.update(
            pgen=pfile + ".pgen",
            pvar=pfile + ".pvar",
            psam=pfile + ".psam",
            keep=f"{OUT}/relatedness/{wc.dataset}.fam",
        )
    else:
        files.update(
            bed=f"{OUT}/qc_final/{wc.dataset}.bed",
            bim=f"{OUT}/qc_final/{wc.dataset}.bim",
            fam=f"{OUT}/qc_final/{wc.dataset}.fam",
        )
    return files


def _gwas_cmd(wc):
    model = _dataset_analysis(wc.dataset, "gwas")["model"]
    ci = _dataset_analysis(wc.dataset, "gwas")["ci"]
    out_prefix = f"{OUT}/gwas/{wc.dataset}"
    covar = f"{OUT}/pca/{wc.dataset}.covariates.txt"
    pfile = _dataset_pfile(wc.dataset)
    if pfile:
        keep = f"{OUT}/relatedness/{wc.dataset}.fam"
        # bfile mode's input is already MAF-filtered by Stage 1 (qc_snps);
        # the pfile/dosage path bypasses that stage entirely (see
        # _gwas_inputs docstring), so it's the only path that needs this
        # threshold applied here instead.
        maf = _dataset_analysis(wc.dataset, "snp_qc")["maf"]
        return (
            f'"{PYTHON}" scripts/run_gwas.py --pfile "{pfile}" --keep "{keep}" '
            f'--covar "{covar}" --model {model} --ci {ci} --maf {maf} --plink2 "{PLINK2}" --out "{out_prefix}"'
        )
    bfile = f"{OUT}/qc_final/{wc.dataset}"
    return (
        f'"{PYTHON}" scripts/run_gwas.py --bfile "{bfile}" --covar "{covar}" '
        f'--model {model} --ci {ci} --plink "{PLINK}" --out "{out_prefix}"'
    )


rule gwas:
    """Stage 8: GWAS association test (logistic regression on case/control status), PCs as covariates.

    Runs plink2 --glm on dosages when the dataset provides a `pfile`
    (imputed data), otherwise plink1.9 --logistic/--linear on the qc_final
    hard-call bfile.
    """
    input:
        unpack(_gwas_inputs),
    output:
        assoc=f"{OUT}/gwas/{{dataset}}.assoc.logistic",
        done=touch(f"{OUT}/done/gwas_{{dataset}}.done"),
    params:
        cmd=_gwas_cmd,
    shell:
        "{params.cmd}"
