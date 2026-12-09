#!/bin/bash
#SBATCH --job-name=fullyuc_admix_prep
#SBATCH --output=logs/fullyuc_admix_prep_%j.out
#SBATCH --error=logs/fullyuc_admix_prep_%j.err
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
# Input preparation for ADMIXTURE (config/analysis_hisp_fullyuc_admixture.yml). Strand-ambiguous SNVs are kept and checked
# against the references (ref_amb_check.py) instead of removed (the config key qc.drop_strand_ambiguous is not read). Inputs:
#  study (the 8,484 association-analysis samples of the 8,607-sample panel, cohort.keep) + HGDP/1kGP >95%-pure references (811) -> QC -> LD prune (r2 < 0.2, 50 kb, step 1)
#  -> <= 250,000 SNPs -> admixture_input (all 811 refs; unsupervised + PCA) and supervised_input (no EAS/CHB, + .pop)
# Pattern of build_full_hisp_ref_pca.sh (explicit tool paths: the plink2 module's "plink" shadows plink 1.9).
set -euo pipefail
cd "${WORK_DIR:-.}"            # working directory: config/, results_dir and logs/ live here
CODE=${CODE_DIR:-.}            # path to this global_ancestry/ folder
source /etc/profile.d/modules.sh 2>/dev/null || true
module load python/3.10.2

PLINK="${PLINK19:-plink} --allow-no-sex"   # PLINK 1.9 (ambiguous-sex samples carry phenotypes)
PLINK2=${PLINK2:-plink2}     # article: PLINK 1.90b3w and PLINK 2.00a3.3lm
CFG=config/analysis_hisp_fullyuc_admixture.yml
cfg() { python3 -c "import yaml,functools; c=yaml.safe_load(open('$CFG')); print(functools.reduce(lambda d,k: d[k], '$1'.split('.'), c))"; }

OUT=$(cfg results_dir); STUDY=$(cfg cohort.plink_prefix); KEEP=$(cfg cohort.keep); SMAP=$(cfg reference.sample_map); VCFPAT=$(cfg reference.vcf_pattern)
MAF=$(cfg qc.maf); GENO=$(cfg qc.geno); WIN=$(cfg prune.ld_window_kb); STEP=$(cfg prune.ld_step); R2=$(cfg prune.ld_r2)
TARGET=$(cfg prune.target_snps); NPC=$(cfg pca.n_pcs); T=$(cfg threads)
W=$OUT/prep; mkdir -p $W $OUT/pruned $OUT/supervised_input $OUT/pca $OUT/logs
echo "versions:"; $PLINK --version | head -1; $PLINK2 --version | head -1

echo "=== 1. study QC: autosomal biallelic ACGT SNPs, chr:pos IDs, geno <= $GENO, MAF >= $MAF, no A/T C/G ==="
echo "panel: $(wc -l < $STUDY.fam) samples; keep: $(wc -l < $KEEP)"
if [ ! -s $W/study_qc.done ]; then   # resumable: steps 1-2 are skipped when their outputs are complete
$PLINK2 --bfile $STUDY --keep $KEEP --autosome --snps-only just-acgt --max-alleles 2 --set-all-var-ids '@:#' --rm-dup exclude-all \
    --geno $GENO --maf $MAF --make-bed --threads $T --out $W/study_qc0
awk '{a=$5$6} a=="AT"||a=="TA"||a=="CG"||a=="GC"{print $2}' $W/study_qc0.bim > $W/study_ambiguous.txt
# strand-ambiguous SNVs kept here (panel_fullyuc_8484 rules); checked against the references in step 3
$PLINK2 --bfile $W/study_qc0 --make-bed --threads $T --out $W/study_qc
echo ok > $W/study_qc.done
fi
echo "study after QC: $(wc -l < $W/study_qc.bim) SNPs, $(wc -l < $W/study_qc.fam) samples; of which strand-ambiguous (A/T, C/G): $(wc -l < $W/study_ambiguous.txt)"

echo "=== 2. reference: extract the study positions per chromosome ==="
if [ ! -s $W/ref_merged.done ]; then
awk 'BEGIN{OFS="\t"}{print $1,$4,$4}' $W/study_qc.bim > $W/study_pos.bed
: > $W/ref_list.txt
for chr in $(seq 1 22); do
    vcf=${VCFPAT/\{chr\}/$chr}
    awk -v c=$chr '$1==c' $W/study_pos.bed > $W/pos.chr$chr.bed
    [ -s $W/pos.chr$chr.bed ] || continue
    $PLINK2 --vcf $vcf --double-id --extract bed1 $W/pos.chr$chr.bed --snps-only just-acgt --max-alleles 2 \
        --set-all-var-ids '@:#' --rm-dup exclude-all --make-bed --threads $T --out $W/ref_chr$chr > /dev/null
    echo "$W/ref_chr$chr" >> $W/ref_list.txt
done
head -1 $W/ref_list.txt > $W/ref_first.txt
tail -n +2 $W/ref_list.txt | awk '{print $1".bed", $1".bim", $1".fam"}' > $W/ref_rest.txt
$PLINK --bfile $(cat $W/ref_first.txt) --merge-list $W/ref_rest.txt --make-bed --out $W/ref_merged > /dev/null
echo ok > $W/ref_merged.done
fi
echo "reference: $(wc -l < $W/ref_merged.bim) SNPs, $(wc -l < $W/ref_merged.fam) samples"

echo "=== 3. merge study + reference (shared SNPs only; strand flip of mismatches, then exclusion) ==="
awk '{print $2}' $W/ref_merged.bim | sort > $W/ref_ids.txt
awk '{print $2}' $W/study_qc.bim | sort > $W/study_ids.txt
comm -12 $W/ref_ids.txt $W/study_ids.txt > $W/shared_ids.txt
echo "shared SNPs: $(wc -l < $W/shared_ids.txt)"
$PLINK --bfile $W/study_qc --extract $W/shared_ids.txt --make-bed --out $W/study_shared > /dev/null
$PLINK --bfile $W/ref_merged --extract $W/shared_ids.txt --make-bed --out $W/ref_shared > /dev/null
echo "--- strand-ambiguous SNVs: allele match + frequency check against the AMR/EUR/AFR references (scripts/ref_amb_check.py)"
$PLINK2 --bfile $W/study_shared --freq --threads $T --out $W/study_shared > /dev/null
for g in AMR EUR AFR; do
    awk -v g=$g '$2==g{print $1, $1}' $SMAP > $W/ref_$g.keep
    $PLINK2 --bfile $W/ref_shared --keep $W/ref_$g.keep --freq --threads $T --out $W/ref_shared_$g > /dev/null
done
python3 $CODE/scripts/ref_amb_check.py --study-bim $W/study_qc.bim --ref-bims "$W/ref_chr*.bim" --ids $W/shared_ids.txt \
    --study-afreq $W/study_shared.afreq --ref-afreq AMR=$W/ref_shared_AMR.afreq EUR=$W/ref_shared_EUR.afreq AFR=$W/ref_shared_AFR.afreq \
    --out $W/ref_amb_check
$PLINK --bfile $W/study_shared --exclude $W/ref_amb_check.exclude --make-bed --out $W/study_shared_c > /dev/null
$PLINK --bfile $W/ref_shared --exclude $W/ref_amb_check.exclude --make-bed --out $W/ref_shared_c > /dev/null
for e in bed bim fam; do mv -f $W/study_shared_c.$e $W/study_shared.$e; mv -f $W/ref_shared_c.$e $W/ref_shared.$e; done
echo "shared SNPs after the ambiguous-SNV check: $(wc -l < $W/study_shared.bim)"
if ! $PLINK --bfile $W/study_shared --bmerge $W/ref_shared --make-bed --out $W/merged0 > $W/merge1.txt 2>&1; then
    echo "allele mismatches: $(wc -l < $W/merged0-merge.missnp); flipping them in the reference"
    $PLINK --bfile $W/ref_shared --flip $W/merged0-merge.missnp --make-bed --out $W/ref_flip > /dev/null
    if ! $PLINK --bfile $W/study_shared --bmerge $W/ref_flip --make-bed --out $W/merged0 > $W/merge2.txt 2>&1; then
        echo "still mismatched after flip: $(wc -l < $W/merged0-merge.missnp); excluded"
        $PLINK --bfile $W/study_shared --exclude $W/merged0-merge.missnp --make-bed --out $W/study_ok > /dev/null
        $PLINK --bfile $W/ref_flip --exclude $W/merged0-merge.missnp --make-bed --out $W/ref_ok > /dev/null
        $PLINK --bfile $W/study_ok --bmerge $W/ref_ok --make-bed --out $W/merged0 > /dev/null
    fi
fi
$PLINK --bfile $W/merged0 --geno $GENO --maf $MAF --make-bed --out $W/merged_qc > /dev/null
echo "merged after QC: $(wc -l < $W/merged_qc.bim) SNPs, $(wc -l < $W/merged_qc.fam) samples"

echo "=== 4. LD prune: r2 < $R2, ${WIN} kb window, step $STEP; thin to <= $TARGET ==="
$PLINK2 --bfile $W/merged_qc --indep-pairwise ${WIN}kb $STEP $R2 --threads $T --out $W/ld > /dev/null
echo "prune.in: $(wc -l < $W/ld.prune.in)"
python3 $CODE/scripts/select_admixture_prune_snps.py --bim $W/merged_qc.bim --prune-in $W/ld.prune.in \
    --target-snps $TARGET --output $W/selected_snps.txt
$PLINK --bfile $W/merged_qc --extract $W/selected_snps.txt --make-bed --out $OUT/pruned/admixture_input > /dev/null
echo "admixture_input: $(wc -l < $OUT/pruned/admixture_input.bim) SNPs, $(wc -l < $OUT/pruned/admixture_input.fam) samples"

echo "=== 5. supervised input: drop EAS references, write .pop (AMR/EUR/AFR for references, - for study) ==="
awk '$2=="EAS"{print $1, $1}' $SMAP > $W/eas_remove.txt
$PLINK --bfile $OUT/pruned/admixture_input --remove $W/eas_remove.txt --make-bed --out $OUT/supervised_input/supervised_input > /dev/null
awk 'NR==FNR{g[$1]=$2; next} {print (($2 in g) ? g[$2] : "-")}' $SMAP $OUT/supervised_input/supervised_input.fam \
    > $OUT/supervised_input/supervised_input.pop
echo "supervised_input: $(wc -l < $OUT/supervised_input/supervised_input.fam) samples; pop labels:"; sort $OUT/supervised_input/supervised_input.pop | uniq -c

echo "=== 6. sample groups (all samples of admixture_input) ==="
awk 'NR==FNR{g[$1]=$2; next} {print $2"\t"(($2 in g) ? g[$2] : "study")}' $SMAP $OUT/pruned/admixture_input.fam > $OUT/pruned/sample_groups.tsv
cut -f2 $OUT/pruned/sample_groups.tsv | sort | uniq -c

echo "=== 7. PCA ($NPC PCs) on admixture_input ==="
$PLINK2 --bfile $OUT/pruned/admixture_input --pca $NPC --threads $T --out $OUT/pca/pca > /dev/null
cat $OUT/pca/pca.eigenval
touch $OUT/prepare_inputs.done
echo done
