#!/bin/bash
#SBATCH --job-name=build_panel
#SBATCH --output=logs/build_panel_%j.out
#SBATCH --error=logs/build_panel_%j.err
#SBATCH --mem=128G
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
##SBATCH --partition=<your_partition>
# Merged Hispanic/Latino genotype panel of the 8,484 GWAS individuals with the imputed genotypes of all five cohorts
# (LAMR, MEX1, MEX2, CLM, YUC), GRCh37. Rules: see README.md. Resumable: finished steps leave a .done flag.
# Used for the global- and local-ancestry analyses (not for the per-cohort GWAS).
#
# Edit the paths below (placeholders; use ABSOLUTE paths, the script changes into $OUT/work),
# then: bash build_panel.sbatch   (or sbatch, with S set to this folder)
set -euo pipefail
source /etc/profile.d/modules.sh 2>/dev/null || true
module load python/3.10.2 2>/dev/null || true   # python3 with numpy, pandas, pyfaidx, pyliftover
OUT=path/to/panel_out                            # output folder
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)  # folder of this script and its helper .py files
                                                 # (under sbatch, set S to the absolute path of this folder instead)
W=$OUT/work
mkdir -p $W $OUT/logs
cd $W
PLINK="path/to/plink --allow-no-sex"             # PLINK 1.9 (article runs: v1.90b3w)
PLINK2=path/to/plink2                            # PLINK 2.0 (article runs: v2.00a3.3LM)
T=16
KEEP=path/to/hisp_gwas_8484.keep                 # FID IID of the 8,484 GWAS individuals (YUC rows: FID "YUC")
FASTA=path/to/grch37/hg19.fa                     # GRCh37 reference FASTA, Ensembl contig names 1..22 (+ .fai index)
CHAIN=path/to/hg38ToHg19.over.chain.gz           # UCSC liftover chain (YUC only)
# per-cohort GWAS input filesets (PLINK 1.9 prefixes, GRCh37, TOPMed-imputed best-guess hard calls);
# MEX1 / MEX2 = the deduplicated MEX / MEX123 filesets (see ../duplicate_check)
declare -A SRC
SRC[LAMR]=path/to/LAMR/raw
SRC[CLM]=path/to/CLM/raw
SRC[MEX1]=path/to/MEX_dedup/raw
SRC[MEX2]=path/to/MEX123_dedup/raw
YUC_PFILE=path/to/YUC/Yuc_topmed.final            # YUC TOPMed-imputed dosages (PLINK 2 pfile, GRCh38)
YUC_GWAS_FAM=path/to/YUC/raw.fam                  # YUC GWAS input .fam (sex, phenotype)
COHORTS="LAMR MEX1 MEX2 CLM YUC"
# lead SNVs (109 non-HLA loci + the 25 local-ancestry targets; His-METAL alleles), force-included.
# Tab-separated, no header: chr pos alleleA alleleB (GRCh37).
LEADS=path/to/leads_force.tsv
echo "start $(date)"; $PLINK --version | head -1; $PLINK2 --version | head -1

echo "=== 1-2. per cohort (5 cohorts in parallel, 3 threads each) ==="
# 1. the 8,484 GWAS samples, autosomal biallelic A/C/G/T SNPs, temporary chr:pos:A2:A1 IDs; records with identical IDs removed (--rm-dup exclude-all)
# 2. harmonize to the GRCh37 FASTA (keep/flip/REF), REF = A2, IDs chr:pos:REF:ALT
step1() {
  local c=$1
  [ -s ${c}_s1.done ] && return 0
  if [ $c != YUC ]; then
    $PLINK2 --bfile ${SRC[$c]} --keep $KEEP --autosome --snps-only just-acgt --max-alleles 2 \
        --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all --make-bed --threads 3 --out ${c}_s1 > /dev/null
  else
    # YUC: imputed dosages (GRCh38) -> best-guess hard calls (plink2 --hard-call-threshold 0.4999999: every dosage is
    # rounded to the nearest genotype, no call set to missing; the same type of call as the LAMR/MEX1/MEX2/CLM imputed
    # hard calls, which carry no missing genotypes), then GRCh38 -> GRCh37 positions (pyliftover, hg38ToHg19 chain)
    awk '$1=="YUC"{print "YUC_"$2}' $KEEP > yuc_keep_iid.txt
    $PLINK2 --pfile $YUC_PFILE --keep yuc_keep_iid.txt --autosome --snps-only just-acgt --max-alleles 2 \
        --hard-call-threshold 0.4999999 --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all --make-bed --threads 3 --out YUC_s1_hg38 > /dev/null
    python3 $S/liftover_yuc.py --bim YUC_s1_hg38.bim --chain $CHAIN --out yuc_lift
    $PLINK2 --bfile YUC_s1_hg38 --exclude yuc_lift.exclude --update-map yuc_lift.newpos --sort-vars \
        --make-pgen --threads 3 --out YUC_s1_hg19tmp > /dev/null
    $PLINK2 --pfile YUC_s1_hg19tmp --make-bed --threads 3 --out YUC_s1 > /dev/null
    python3 $S/fix_yuc_fam.py YUC_s1.fam $YUC_GWAS_FAM $YUC_PFILE.psam YUC_s1.fam.gwas
    cp YUC_s1.fam YUC_s1.fam.from_psam; cp YUC_s1.fam.gwas YUC_s1.fam
    rm -f YUC_s1_hg19tmp.p*
  fi
  echo ok > ${c}_s1.done
}
step2() {
  local c=$1
  [ -s ${c}_h.done ] && return 0
  python3 $S/harmonize_to_fasta.py --bim ${c}_s1.bim --fasta $FASTA --keep-ambiguous --force $LEADS --out ${c}_harm
  local FLIP=""; [ -s ${c}_harm.flip ] && FLIP="--flip ${c}_harm.flip"
  $PLINK --bfile ${c}_s1 --extract ${c}_harm.keep $FLIP --keep-allele-order --make-bed --out ${c}_h0 > /dev/null
  $PLINK --bfile ${c}_h0 --a2-allele ${c}_harm.ref 2 1 --make-bed --out ${c}_h1 > /dev/null
  # rename IDs
  awk 'NR==FNR{m[$1]=$2; next} {if(!($2 in m)){print "missing "$2 > "/dev/stderr"; exit 1}; $2=m[$2]; print}' OFS='\t' ${c}_harm.rename ${c}_h1.bim > ${c}_h.bim
  mv ${c}_h1.bed ${c}_h.bed; mv ${c}_h1.fam ${c}_h.fam
  # every kept variant must now carry A2 == REF and A1 == ALT of its new ID
  awk -v c=$c '{split($2,a,":"); if(a[3]!=$6 || a[4]!=$5) bad++} END{print c" REF/ALT vs A2/A1 mismatches:", bad+0; if(bad) exit 1}' ${c}_h.bim
  rm -f ${c}_h0.*
  echo ok > ${c}_h.done
}
cohort() { set -e; step1 $1 > logs_${1}.txt 2>&1; step2 $1 >> logs_${1}.txt 2>&1; }
declare -A PID
for c in $COHORTS; do cohort $c & PID[$c]=$!; done
fail=0
for c in $COHORTS; do if ! wait ${PID[$c]}; then echo "FAILED: $c"; tail -20 logs_${c}.txt; fail=1; fi; done
[ $fail -eq 0 ] || exit 1
for c in $COHORTS; do echo "--- $c"; cat logs_${c}.txt; echo "$c step1: $(wc -l < ${c}_s1.fam) samples, $(wc -l < ${c}_s1.bim) SNPs; harmonized: $(wc -l < ${c}_h.bim) SNPs"; done

echo "=== 3. SNVs present in all five cohorts (identical chr:pos:REF:ALT); lead SNVs found in any cohort ==="
for c in $COHORTS; do cut -f2 ${c}_h.bim | sort > ${c}_ids.sorted; done
cp LAMR_ids.sorted common0.txt
for c in MEX1 MEX2 CLM YUC; do comm -12 common0.txt ${c}_ids.sorted > tmp.txt; mv tmp.txt common0.txt; done
echo "shared by all five: $(wc -l < common0.txt)"
cat *_harm.forced | sort -u > leads_ids.txt
for c in $COHORTS; do echo "$c lead SNVs kept: $(wc -l < ${c}_harm.forced)"; done
echo "lead SNV IDs (any cohort): $(wc -l < leads_ids.txt) for $(wc -l < $LEADS) lead positions"
cat *_harm.ambiguous | sort -u > ambiguous_ids.txt
# cohort-specific coverage gaps (> 1 Mb without SNVs in one cohort, covered by the other four): SNVs shared by the
# other four are added with that cohort missing (gap_fill.py)
python3 $S/gap_fill.py . gapfill
sort -u common0.txt gapfill.ids > common0g.txt
echo "shared by all five + gap-fill: $(wc -l < common0g.txt)"

echo "=== 4. per-cohort variant missingness < 0.02 (on the shared SNVs) ==="
: > geno_fail.txt
for c in $COHORTS; do
  $PLINK --bfile ${c}_h --extract common0g.txt --keep-allele-order --missing --out ${c}_miss > /dev/null
  awk 'NR>1 && $5>=0.02{print $2}' ${c}_miss.lmiss > ${c}_geno_fail.txt
  echo "$c: $(wc -l < ${c}_geno_fail.txt) shared SNVs with missingness >= 0.02"
  cat ${c}_geno_fail.txt >> geno_fail.txt
done
sort -u geno_fail.txt > geno_fail.sorted
comm -23 common0g.txt geno_fail.sorted > common1.txt
echo "shared (or gap-fill) and missingness < 0.02 in every cohort with data: $(wc -l < common1.txt)"

echo "=== 5. allele-frequency check of the strand-ambiguous SNVs (amb_af_filter.py) ==="
mkdir -p freq_common1
for c in $COHORTS; do $PLINK2 --bfile ${c}_h --extract common1.txt --freq --threads $T --out freq_common1/$c > /dev/null; done
python3 $S/amb_af_filter.py freq_common1 ambiguous_ids.txt leads_ids.txt amb_check
sort amb_check.drop > amb_drop.sorted
comm -23 common1.txt amb_drop.sorted > common2.txt
sort -u common2.txt leads_ids.txt > final0.txt
echo "after ambiguous check: $(wc -l < common2.txt); plus lead SNVs: $(wc -l < final0.txt)"

echo "=== 6. merge (plink 1.9, union so that a lead SNV absent from a cohort is missing there), MAF >= 0.01 (leads exempt) ==="
for c in $COHORTS; do
  $PLINK --bfile ${c}_h --extract final0.txt --keep-allele-order --make-bed --out ${c}_m > /dev/null
  echo "$c: $(wc -l < ${c}_m.bim) SNVs"
done
printf "%s\n" MEX1_m MEX2_m CLM_m YUC_m > merge_list.txt
$PLINK --bfile LAMR_m --merge-list merge_list.txt --keep-allele-order --make-bed --out merged0 > merge.log 2>&1 || { tail -30 merge.log; exit 1; }
$PLINK2 --bfile merged0 --freq --threads $T --out merged0 > /dev/null
awk 'NR==FNR{l[$1]=1; next} FNR>1 {f=$5; m=(f<0.5)?f:1-f; if(m<0.01 && !($2 in l)) print $2}' leads_ids.txt merged0.afreq > maf_fail.txt
echo "MAF < 0.01 (non-lead) removed: $(wc -l < maf_fail.txt)"
$PLINK --bfile merged0 --exclude maf_fail.txt --keep-allele-order --make-bed --out $OUT/Hispanic_fullyuc_8484 > /dev/null
echo "panel: $(wc -l < $OUT/Hispanic_fullyuc_8484.fam) samples, $(wc -l < $OUT/Hispanic_fullyuc_8484.bim) SNVs"
cp leads_ids.txt $OUT/lead_snv_ids.txt
# cohort label per sample
for c in $COHORTS; do awk -v c=$c '{print $1"\t"$2"\t"c}' ${c}_m.fam; done > $OUT/sample_cohort.tsv
rm -f merged0.bed
echo "end $(date)"
touch $OUT/build.done
