#!/bin/bash
# Tractor scans (Hail linear regression, 10 PCs) on the local-ancestry runs.
#   tasks 0-10  multiway model (AMR, EUR, AFR; AFR reference) on the windowed chromosomes of the "windows" run
#   tasks 11-13 multiway model on the whole-chromosome runs: chr6 (wc6, HLA excluded), chr11 and chr16 (wc1116)
#   tasks 14-19 collapsed models AMR vs Non_AMR and EUR vs Non_EUR on chr10, chr11, chr16 of the "windows" run
#               (inputs from collapse_groups.py)
# Usage: LA_RESULTS_DIR=... CODE_DIR=path/to/tractor_association PHENO_FAM=path/to/Hispanic_gwas8484.fam #        sbatch tractor_scans.sbatch
# PHENO_FAM: PLINK .fam of the 8,484 individuals (phenotype 2 = case, 1 = control).
# Needs Java 11 for Hail (set JAVA_HOME or load a java module) and Python 3.10 with hail 0.2.137 (install_hail_local.sh).
#SBATCH --job-name=tractor_scans
#SBATCH --output=logs/tractor_scans_%a_%j.out
#SBATCH --error=logs/tractor_scans_%a_%j.err
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --array=0-19

module load java 2>/dev/null || true

RES=$LA_RESULTS_DIR
SC=$CODE_DIR/scripts
FAM=$PHENO_FAM
PCA=$RES/pca/hisp_yuc_pca.eigenvec

WCHR=(1 3 5 6 7 10 11 12 15 16 17)
t=$SLURM_ARRAY_TASK_ID

run_multiway () { # chr tractor_dir out_tsv
  local CHR=$1 TDIR=$2 OUT=$3
  mkdir -p "$(dirname "$OUT")"
  bash $SC/tractor_gwas_multiway_chr.sh \
    --chr "$CHR" \
    --hapcount-files "${TDIR}/chr${CHR}.phased.anc0.hapcount.txt,${TDIR}/chr${CHR}.phased.anc1.hapcount.txt,${TDIR}/chr${CHR}.phased.anc2.hapcount.txt" \
    --dosage-files "${TDIR}/chr${CHR}.phased.anc0.dosage.txt,${TDIR}/chr${CHR}.phased.anc1.dosage.txt,${TDIR}/chr${CHR}.phased.anc2.dosage.txt" \
    --ancestry-labels "AMR,EUR,AFR" \
    --reference-ancestry "AFR" \
    --phenotype "$FAM" \
    --phenotype-format "fam" \
    --fam-case-code "2" \
    --fam-control-code "1" \
    --pca-enabled "true" \
    --pca-file "$PCA" \
    --pca-format "plink_eigenvec" \
    --pca-has-header "false" \
    --pca-fid-column "FID" \
    --pca-iid-column "IID" \
    --pca-n-pcs "10" \
    --min-hap-count "10" \
    --hail-min-partitions "32" \
    --output-tsv "$OUT" \
    --script-path "$SC/tractor_gwas_multiway_chr.py" \
    --python-module "python/3.10.2"
}

if [ "$t" -le 10 ]; then
  C=${WCHR[$t]}
  run_multiway $C $RES/windows/tractor $RES/tractor_gwas_multiway/chr${C}.multiway.gwas.tsv
elif [ "$t" -eq 11 ]; then
  run_multiway 6 $RES/wc6/tractor $RES/tractor_gwas_multiway/chr6_wholechr.multiway.gwas.tsv
elif [ "$t" -eq 12 ]; then
  run_multiway 11 $RES/wc1116/tractor $RES/tractor_gwas_multiway/chr11_wholechr_v2.multiway.gwas.tsv
elif [ "$t" -eq 13 ]; then
  run_multiway 16 $RES/wc1116/tractor $RES/tractor_gwas_multiway/chr16_wholechr.multiway.gwas.tsv
else
  k=$((t-14))
  CHRS=(10 11 16)
  CHR=${CHRS[$((k % 3))]}
  if [ "$k" -lt 3 ]; then I=AMR; J=Non_AMR; else I=EUR; J=Non_EUR; fi
  CDIR=$RES/windows/tractor_collapsed
  OUTDIR=$RES/tractor_gwas_collapsed
  mkdir -p "$OUTDIR"
  bash $SC/tractor_gwas_pairwise_chr.sh \
    --chr "$CHR" \
    --anc-hapcount "${CDIR}/chr${CHR}.phased.${I}.hapcount.txt" \
    --anc-i-dosage "${CDIR}/chr${CHR}.phased.${I}.dosage.txt" \
    --anc-j-dosage "${CDIR}/chr${CHR}.phased.${J}.dosage.txt" \
    --label-i "$I" \
    --label-j "$J" \
    --phenotype "$FAM" \
    --phenotype-format "fam" \
    --fam-case-code "2" \
    --fam-control-code "1" \
    --table-iid-column "IID" \
    --table-phenotype-column "PHENO" \
    --pca-enabled "true" \
    --pca-file "$PCA" \
    --pca-format "plink_eigenvec" \
    --pca-has-header "false" \
    --pca-fid-column "FID" \
    --pca-iid-column "IID" \
    --pca-n-pcs "10" \
    --min-partitions "32" \
    --output-tsv "${OUTDIR}/chr${CHR}.model_${I}_${J}.gwas.tsv" \
    --script-path "$SC/tractor_gwas_pairwise_chr.py" \
    --python-module "python/3.10.2"
fi
