#!/bin/bash
#SBATCH --job-name=fullyuc_reference_only
#SBATCH --output=logs/reference_only_%j.out
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
# Reference-only outputs for config/analysis_hisp_fullyuc_admixture.yml (run after prepare_inputs.sbatch): reference PCA on the
# ADMIXTURE input (Supplementary Figure S3), Hudson Fst of the 11 reference populations at the SNPs of prep/merged_qc
# (Supplementary Table ST3), missingness of the ADMIXTURE input (all; YUC).
set -euo pipefail
cd "${WORK_DIR:-.}"
CFG=config/analysis_hisp_fullyuc_admixture.yml
cfg() { python3 -c "import yaml,functools; c=yaml.safe_load(open('$CFG')); print(functools.reduce(lambda d,k: d[k], '$1'.split('.'), c))"; }
P2=${PLINK2:-plink2}   # article: PLINK 2.00a3.3lm
OUT=results_hisp_fullyuc_admixture
D=$OUT/reference_only; mkdir -p $D
SMAP=$(cfg reference.sample_map)
awk '{print $1, $1}' $SMAP > $D/ref.keep
# population of each reference individual: 'FID IID population' (11 HGDP/1kGP populations), config reference.pop_cluster
cp $(cfg reference.pop_cluster) $D/pop_cluster.txt
cmp <(cut -d' ' -f1 $D/pop_cluster.txt | sort) <(cut -d' ' -f1 $D/ref.keep | sort) && echo "pop_cluster = sample map individuals"
awk '$1=="YUC"{print $1, $2}' $(cfg cohort.sample_cohort) > $D/yuc.keep
cut -f2 $OUT/prep/merged_qc.bim > $D/merged_qc.snps
$P2 --bfile $OUT/pruned/admixture_input --keep $D/ref.keep --pca 10 --threads 1 --memory 1500 --out $D/reference_pca
$P2 --bfile $OUT/prep/ref_ok --keep $D/ref.keep --extract $D/merged_qc.snps --within $D/pop_cluster.txt --fst CATPHENO method=hudson \
    --threads 1 --memory 1500 --out $D/reference_fst
$P2 --bfile $OUT/pruned/admixture_input --missing sample-only --threads 1 --memory 1500 --out $D/admixture_input_missing
$P2 --bfile $OUT/pruned/admixture_input --keep $D/yuc.keep --missing variant-only --threads 1 --memory 1500 --out $D/admixture_input_yuc_missing
echo done
