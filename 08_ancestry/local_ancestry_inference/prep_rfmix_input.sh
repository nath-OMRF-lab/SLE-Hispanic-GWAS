#!/usr/bin/env bash
# RFMix/phasing input = the merged five-cohort panel (panel_fullyuc_8484) minus the strand-ambiguous SNVs that failed the
# reference allele/frequency check (rfmix_ref_ambiguous_exclude.txt, one variant ID per line), lead SNVs exempt
# (lead_snv_ids.txt). Both lists are written by the panel build (upstream, not part of this folder).
# Usage: bash prep_rfmix_input.sh <panel_dir> <out_dir>
#   <panel_dir> holds Hispanic_fullyuc_8484.{bed,bim,fam}, rfmix_ref_ambiguous_exclude.txt, lead_snv_ids.txt
# Output: <out_dir>/Hispanic_fullyuc_8484_rfmix.{bed,bim,fam} = cohort.plink_prefix of configs/analysis.yml
set -euo pipefail
P=$1
O=$2
mkdir -p $O; cd $O
module load plink2/1.90b3w 2>/dev/null || true   # article: PLINK 1.90b3w ("plink" on PATH)
grep -vxFf $P/lead_snv_ids.txt $P/rfmix_ref_ambiguous_exclude.txt > exclude_ambiguous_nonlead.txt
echo "exclude list $(wc -l < $P/rfmix_ref_ambiguous_exclude.txt); leads exempted $(( $(wc -l < $P/rfmix_ref_ambiguous_exclude.txt) - $(wc -l < exclude_ambiguous_nonlead.txt) )); excluded $(wc -l < exclude_ambiguous_nonlead.txt)"
plink --bfile $P/Hispanic_fullyuc_8484 --exclude exclude_ambiguous_nonlead.txt --make-bed --allow-no-sex --threads 4 --out Hispanic_fullyuc_8484_rfmix > /dev/null
grep -E "variants (loaded|and)|people" Hispanic_fullyuc_8484_rfmix.log
cmp Hispanic_fullyuc_8484_rfmix.fam $P/Hispanic_fullyuc_8484.fam && echo "fam identical"
md5sum Hispanic_fullyuc_8484_rfmix.{bed,bim,fam} exclude_ambiguous_nonlead.txt | tee md5.txt
