# Post-GWAS: YUC summary statistics to GRCh37

YUC was analysed on TOPMed-imputed dosages (GRCh38). Before the meta-analysis
(`../../03_meta_analysis`), its summary statistics were moved to GRCh37. Only the
positions change; alleles and effect estimates are not touched.

```
python make_grch37_map.py  --in Yuc_topmed_imputed_3pc.tsv --out snp_grch37_map.tsv
python build_yuc_grch37.py --map snp_grch37_map.tsv --in Yuc_topmed_imputed_3pc.tsv --out Yuc_topmed_imputed_3pc_GRCh37.tsv
```

- `build_yuc_grch37.py`: the step used for the article, with its file paths turned into arguments.
  - It drops SNP IDs that are not unique on either side (about 1,400 of 7.75 M variants).
  - It drops variants whose chromosome differs between builds.
  - It drops variants with no GRCh37 position.
- `make_grch37_map.py`: a **reconstruction**. The article's SNP → GRCh37 map was made with pyliftover and the UCSC hg38ToHg19 chain, but that one-off script was not kept. This script performs the same operation.
