#!/bin/bash
# Per-sample Tractor local-ancestry haplotype counts (anc0 = AMR, anc1 = EUR, anc2 = AFR) at the lead-SNP positions of the
# tested loci (config/la107_targets.tsv), keeping every marker within +/-25 kb so the nearest marker can be used where the
# lead SNP itself is absent. One array task per (run, chromosome) pair of config/la_tasks.txt, made with
#   awk -F'\t' 'NR>1 && $6!="excluded_MHC" {print $6":"$3}' config/la107_targets.tsv | sort -u > config/la_tasks.txt
# Usage: LA_RESULTS_DIR=... CODE_DIR=path/to/tractor_association sbatch --array=0-30 extract_la110.sbatch
# Output: $LA_RESULTS_DIR/leadsnp_extract/la110/<run>.chr<N>.anc<a>.hapcount.txt
#SBATCH --job-name=extract_la110
#SBATCH --output=logs/extract_la110_%a_%j.out
#SBATCH --error=logs/extract_la110_%a_%j.err
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
set -euo pipefail
RES=$LA_RESULTS_DIR
TARGETS=$CODE_DIR/config/la107_targets.tsv
TASK=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $CODE_DIR/config/la_tasks.txt)
src=${TASK%%:*}; c=${TASK##*:}
IN=$RES/$src/tractor
pos=$(awk -F'\t' -v c=$c -v s=$src 'NR>1 && $3==c && $6==s {printf "%s%s", sep, $5; sep=","}' $TARGETS)
[ -z "$pos" ] && { echo "no targets for $src chr$c"; exit 0; }
OUT=$RES/leadsnp_extract/la110; mkdir -p $OUT
for a in 0 1 2; do
  awk -v P="$pos" 'BEGIN{n=split(P,t,",")} NR==1{print; next} {for(i=1;i<=n;i++) if ($2>=t[i]-25000 && $2<=t[i]+25000) {print; next}}' \
      $IN/chr$c.phased.anc$a.hapcount.txt > $OUT/$src.chr$c.anc$a.hapcount.txt
  echo "$src chr$c anc$a: $(($(wc -l < $OUT/$src.chr$c.anc$a.hapcount.txt)-1)) markers"
done
