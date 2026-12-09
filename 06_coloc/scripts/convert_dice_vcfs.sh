#!/usr/bin/env bash
set -euo pipefail

DATA_DIR="${1:-Data}"
OUT_DIR="${2:-$DATA_DIR}"

if ! command -v bcftools >/dev/null 2>&1; then
  echo "ERROR: bcftools is not available in PATH"
  exit 1
fi

mkdir -p "$OUT_DIR"

shopt -s nullglob
vcf_files=("$DATA_DIR"/*.vcf)

if [ ${#vcf_files[@]} -eq 0 ]; then
  echo "No VCF files found in: $DATA_DIR"
  exit 1
fi

header=$'chr\tpos\trsID\teGeneID\teGeneName\tbeta_eQTL\tpval_eQTL'

echo "Found ${#vcf_files[@]} VCF files in $DATA_DIR"

for vcf in "${vcf_files[@]}"; do
  base_name="$(basename "$vcf")"
  stem="${base_name%.vcf}"

  safe_stem="$(echo "$stem" | sed -E 's/[[:space:]]+/_/g; s/[()]//g; s/[^A-Za-z0-9._-]/_/g; s/_+/_/g')"
  out_file="$OUT_DIR/${safe_stem}_eQTL.tsv"

  tmp_file="$(mktemp)"
  bcftools query -f '%CHROM\t%POS\t%ID\t%INFO/Gene\t%INFO/GeneSymbol\t%INFO/Beta\t%INFO/Pvalue\n' "$vcf" > "$tmp_file"

  {
    printf '%s\n' "$header"
    cat "$tmp_file"
  } > "$out_file"

  rm -f "$tmp_file"

  n_rows=$(( $(wc -l < "$out_file") - 1 ))
  echo "Converted: $base_name -> $(basename "$out_file") (${n_rows} rows)"
done

echo "Done. Output files are in: $OUT_DIR"
