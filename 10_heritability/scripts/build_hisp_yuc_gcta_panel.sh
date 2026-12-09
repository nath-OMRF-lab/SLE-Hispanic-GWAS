#!/usr/bin/env bash
# Build the Hispanic+Yuc (5-cohort, deduplicated) genotype panel for GCTA
# GREML, mirroring exactly how the old hisp4_metal panel
# (results/11_covldsc/genotypes/hisp_maf_cm, 4-cohort, no Yuc) was built:
# common-SNP intersection merge (near-zero missingness, unlike the UNION
# merge used for susiexSNAKmake's in-sample LD panel -- GRM/h2 estimation
# is sensitive to structured missingness in a way LD-window fine-mapping
# is not) -> MAF filter -> cM map annotation -> KING-relatedness filter
# (removes cryptic relatives, on top of the cross-cohort dedup already
# baked into the source genotypes_final cohorts) -> HM3 SNP restriction.
set -euo pipefail

#
# Public copy: the input paths were hard-coded cluster paths; they are now
# environment variables (run from the pipeline folder):
#   LAMR_BFILE CLM_BFILE MEX1_BFILE MEX2_BFILE YUC_BFILE  per-cohort PLINK prefixes
#       (hg19, after the cross-cohort duplicate removal)
#   GENETIC_MAP_DIR  folder with genetic_map_chr<N>_combined_b37.txt
# Outputs (paths expected by configs/analysis.yml gcta_panels.hisp_yuc):
#   results/11_covldsc/genotypes/hisp_yuc_maf_cm.{bed,bim,fam}
#   results/11_covldsc/pca/hisp_yuc_pca.eigenvec
BASE=$(pwd)
: "${LAMR_BFILE:?set LAMR_BFILE}" "${CLM_BFILE:?set CLM_BFILE}" "${MEX1_BFILE:?set MEX1_BFILE}"
: "${MEX2_BFILE:?set MEX2_BFILE}" "${YUC_BFILE:?set YUC_BFILE}" "${GENETIC_MAP_DIR:=resources/genetic_map}"
GENETIC_MAP_DIR=$(readlink -f "$GENETIC_MAP_DIR")
WORK=$BASE/results/11_covldsc/genotypes/hisp_yuc_work
OUT_DIR=$BASE/results/11_covldsc/genotypes
mkdir -p "$WORK" "$OUT_DIR"
cd "$WORK"

declare -A SRC
SRC[LAMR]=$(readlink -f "$LAMR_BFILE.bed"); SRC[LAMR]=${SRC[LAMR]%.bed}
SRC[CLM]=$(readlink -f "$CLM_BFILE.bed"); SRC[CLM]=${SRC[CLM]%.bed}
SRC[MEX_dedup_v2]=$(readlink -f "$MEX1_BFILE.bed"); SRC[MEX_dedup_v2]=${SRC[MEX_dedup_v2]%.bed}
SRC[MEX123_dedup_v2]=$(readlink -f "$MEX2_BFILE.bed"); SRC[MEX123_dedup_v2]=${SRC[MEX123_dedup_v2]%.bed}
SRC[YUC]=$(readlink -f "$YUC_BFILE.bed"); SRC[YUC]=${SRC[YUC]%.bed}

echo "=== [$(date)] Step 1: rename variant IDs to chr:pos scheme, autosomes only ==="
module load plink2/2.00a3.3lm
for name in LAMR CLM MEX_dedup_v2 MEX123_dedup_v2 YUC; do
  echo "-- $name: ${SRC[$name]}"
  plink2 --bfile "${SRC[$name]}" \
    --autosome \
    --set-all-var-ids '@:#' \
    --new-id-max-allele-len 400 missing \
    --rm-dup exclude-all \
    --make-bed \
    --out "${name}_id" \
    > "${name}_step1.log" 2>&1
  echo "   -> $(wc -l < ${name}_id.bim) SNPs; $(wc -l < ${name}_id.fam) samples"
done
module unload plink2/2.00a3.3lm

echo "=== [$(date)] Step 2: common chr:pos IDs across all 5 (intersection, not union) ==="
for name in LAMR CLM MEX_dedup_v2 MEX123_dedup_v2 YUC; do
  cut -f2 "${name}_id.bim" | sort -u > "${name}_ids.sorted"
done
cp LAMR_ids.sorted common_ids.txt
for name in CLM MEX_dedup_v2 MEX123_dedup_v2 YUC; do
  comm -12 common_ids.txt "${name}_ids.sorted" > common_ids.tmp
  mv common_ids.tmp common_ids.txt
done
for name in LAMR CLM MEX_dedup_v2 MEX123_dedup_v2 YUC; do
  awk -F'\t' '$5==$6 {print $2}' "${name}_id.bim"
done | sort -u > degenerate_ids.txt
comm -23 common_ids.txt degenerate_ids.txt > common_ids.clean
mv common_ids.clean common_ids.txt
N_COMMON=$(wc -l < common_ids.txt)
echo "Common, non-degenerate autosomal SNP IDs across all 5 cohorts: $N_COMMON"
if [ "$N_COMMON" -lt 10000 ]; then
  echo "FATAL: common SNP count implausibly low ($N_COMMON)." >&2
  exit 1
fi

echo "=== [$(date)] Step 3: extract common SNPs from each cohort ==="
module load plink2/2.00a3.3lm
for name in LAMR CLM MEX_dedup_v2 MEX123_dedup_v2 YUC; do
  plink2 --bfile "${name}_id" --extract common_ids.txt --make-bed --out "${name}_common" \
    > "${name}_step3.log" 2>&1
done
module unload plink2/2.00a3.3lm

echo "=== [$(date)] Step 4: iterative bmerge (plink1.9, intersection) with missnp retry ==="
module load plink2/1.90b3w
merge_pair () {
  local a=$1 b=$2 out=$3
  if plink --bfile "$a" --bmerge "${b}.bed" "${b}.bim" "${b}.fam" \
      --allow-no-sex --make-bed --out "$out" > "${out}.mergelog" 2>&1; then
    return 0
  fi
  if [ -f "${out}-merge.missnp" ]; then
    n_conflict=$(wc -l < "${out}-merge.missnp")
    echo "  $out: $n_conflict conflicts -- excluding from both sides and retrying"
    plink --bfile "$a" --exclude "${out}-merge.missnp" --allow-no-sex --make-bed --out "${a}_cf" >> "${out}.mergelog" 2>&1
    plink --bfile "$b" --exclude "${out}-merge.missnp" --allow-no-sex --make-bed --out "${b}_cf" >> "${out}.mergelog" 2>&1
    plink --bfile "${a}_cf" --bmerge "${b}_cf.bed" "${b}_cf.bim" "${b}_cf.fam" \
      --allow-no-sex --make-bed --out "$out" >> "${out}.mergelog" 2>&1
  else
    echo "FATAL: bmerge failed for reasons other than allele conflicts -- see ${out}.mergelog" >&2
    tail -40 "${out}.mergelog" >&2
    exit 1
  fi
}
merge_pair LAMR_common CLM_common m1
merge_pair m1 MEX_dedup_v2_common m2
merge_pair m2 MEX123_dedup_v2_common m3
merge_pair m3 YUC_common m4
echo "  merged (pre-QC): $(wc -l < m4.fam) samples, $(wc -l < m4.bim) SNPs"
module unload plink2/1.90b3w

echo "=== [$(date)] Step 5: restore original rsIDs (from LAMR's own bim) where unambiguous ==="
python3 - "${SRC[LAMR]}.bim" m4.bim > update_names.txt <<'PYEOF'
import sys
lamr_bim_path, merged_bim_path = sys.argv[1], sys.argv[2]
pos_to_rsids = {}
with open(lamr_bim_path) as fh:
    for line in fh:
        chrom, rsid, cm, pos, a1, a2 = line.rstrip("\n").split("\t")
        pos_to_rsids.setdefault(f"{chrom}:{pos}", set()).add(rsid)
with open(merged_bim_path) as fh:
    for line in fh:
        chrom, chrpos_id, cm, pos, a1, a2 = line.rstrip("\n").split("\t")
        rsids = pos_to_rsids.get(chrpos_id)
        if rsids and len(rsids) == 1:
            rsid = next(iter(rsids))
            if rsid not in (".", "", chrpos_id):
                print(f"{chrpos_id}\t{rsid}")
PYEOF

module load plink2/1.90b3w
plink --bfile m4 --update-name update_names.txt --allow-no-sex --make-bed --out m5_named \
  > m5_named.log 2>&1

echo "=== [$(date)] Step 6: MAF filter (>=0.01) ==="
plink --bfile m5_named --maf 0.01 --allow-no-sex --make-bed --out hisp_yuc_maf \
  > hisp_yuc_maf.log 2>&1
echo "  post-MAF: $(wc -l < hisp_yuc_maf.fam) samples, $(wc -l < hisp_yuc_maf.bim) SNPs"

echo "=== [$(date)] Step 7: cM map annotation ==="
plink --bfile hisp_yuc_maf \
  --cm-map "$GENETIC_MAP_DIR/genetic_map_chr@_combined_b37.txt" \
  --allow-no-sex --make-bed --out hisp_yuc_maf_cm \
  > hisp_yuc_maf_cm.log 2>&1
module unload plink2/1.90b3w

echo "=== [$(date)] Step 8: KING-relatedness filter (remove cryptic relatives, kinship>0.0884) ==="
module load plink2/2.00a3.3lm
plink2 --bfile hisp_yuc_maf_cm --king-cutoff 0.0884 --make-bed \
  --out "$OUT_DIR/hisp_yuc_maf_cm" \
  > king_filter.log 2>&1
module unload plink2/2.00a3.3lm

echo "=== [$(date)] Step 9: PCA (top 10) on the final QC'd panel ==="
mkdir -p "$BASE/results/11_covldsc/pca"
module load plink2/2.00a3.3lm
plink2 --bfile "$OUT_DIR/hisp_yuc_maf_cm" --pca 10 \
  --out "$BASE/results/11_covldsc/pca/hisp_yuc_pca" \
  > pca.log 2>&1
module unload plink2/2.00a3.3lm

echo "=== [$(date)] DONE ==="
echo "Final panel: $OUT_DIR/hisp_yuc_maf_cm.{bed,bim,fam}"
echo "Samples: $(wc -l < $OUT_DIR/hisp_yuc_maf_cm.fam)"
echo "SNPs:    $(wc -l < $OUT_DIR/hisp_yuc_maf_cm.bim)"
echo "Case/control breakdown (.fam col6, 2=case/1=control):"
awk '{print $6}' "$OUT_DIR/hisp_yuc_maf_cm.fam" | sort | uniq -c
echo "PCA: $BASE/results/11_covldsc/pca/hisp_yuc_pca.eigenvec"
