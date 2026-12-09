# Per-cohort QC, PCA and association (gwassnakemake)

## What it does in the article
Runs the same quality control, principal component analysis and logistic association test separately in each of
the five Hispanic/Latino cohorts (LAMR, MEX1, MEX2, CLM, YUC). Its outputs are the per-cohort summary statistics
that enter the His-METAL / MR-MEGA and nine-cohort meta-analyses, LDSC and the leave-one-out analyses; the
per-cohort Manhattan plots (Supplementary Figure 2a; the QQ plots in that figure are not made by this pipeline);
and the per-cohort counts of individuals and variants removed by QC, the variant counts and the genomic inflation
(lambda, lambda1000) reported in Methods "Genotyping, imputation, and quality control" and "Association testing
and meta-analyses", the Supplemental Methods and Table 1.

## Inputs
One PLINK 1.9 fileset per cohort (`.bed/.bim/.fam`, GRCh37), listed in `config/data.yaml`:

| article name | dataset key in config | input |
|---|---|---|
| LAMR | `LAMR_3pc` | TOPMed-imputed best-guess genotypes |
| MEX1 | `MEX_dedup_v2_3pc` | MEX after the cross-cohort duplicate removal (`../pre_pipeline`) |
| MEX2 | `MEX123_dedup_v2_3pc` | MEX123 after the cross-cohort duplicate removal (`../pre_pipeline`) |
| CLM | `CLM_3pc` | TOPMed-imputed best-guess genotypes |
| YUC | `Yuc_topmed_imputed_3pc` | array genotypes (`bfile`) + TOPMed-imputed dosages (`pfile`, `.pgen/.pvar/.psam`, GRCh38) |

- `.fam` column 6 holds case/control status (1 = control, 2 = case). For YUC the phenotype is read from the
  `.psam` column `PHENO1`.
- `resources/NCBI37.3.gene.loc`: NCBI gene locations, GRCh37 (the public MAGMA gene-location file; columns: gene ID,
  chr, start, end, strand, symbol). Used only to label genes in the descriptive "significant hits" table.

## Software
- Snakemake (dry run checked with 9.23.1), Python 3.12 with pandas, PyYAML, openpyxl
- PLINK v1.9.0-b.7.11 (QC, pruning, relatedness, PCA, logistic regression on hard calls)
- PLINK v2.0.0-a.7.1 (YUC: `--glm` on dosages; case/control frequencies from the dosages)
- R 4.6.1 with data.table, ggplot2, jsonlite (Manhattan plot)

## How to run
```bash
cd pipeline
cp config/data.example.yaml     config/data.yaml       # then set the input paths
cp config/analysis.example.yaml config/analysis.yaml
cp config/software.example.yaml config/software.yaml   # then set the plink / plink2 / Rscript paths
snakemake -n --cores 1        # dry run
snakemake --cores 4
```
`config/config_loader.py` reads these three file names and checks that every input file and binary exists.

## Stages and key parameters (article values)
| stage (rule) | what it does | article setting |
|---|---|---|
| `qc_snps` | variant QC (PLINK 1.9) | autosomes only; `--geno 0.05`; `--maf 0.01`; `--hwe 1e-6` |
| `qc_samples_missing` | individual QC | `--mind 0.05` |
| `prune_snps` | LD pruning for relatedness and PCA | `--indep-pairwise 50kb 5 0.2` |
| `relatedness` | remove related individuals | `--rel-cutoff 0.125` on the pruned variants |
| `final_qc` | apply the keep-list | |
| `pca` | `--pca 20` on the pruned variants | |
| `select_pcs` | covariates | first 3 PCs forced (`overrides: pca: n_pcs: 3` in `data.yaml`) |
| `gwas` | logistic regression, additive model, 3 PCs as covariates | PLINK 1.9 `--logistic hide-covar beta --ci 0.95`; YUC: PLINK 2 `--glm hide-covar cols=+beta,-orbeta --maf 0.01` on the dosages of the individuals that passed QC |
| `format_gwas` | sorted, tab-separated summary statistics with A2 added | |
| `manhattan` | Manhattan plot, lambda and lambda1000 | lines at P = 5e-8 and 1e-5 |
| `freq_case_control`, `sig_hits_freq_table` | case/control allele frequencies of variants with P < 0.05 | descriptive only |
| `qc_report` | Excel workbook: QC waterfall (counts removed per step), parameters, GWAS summary | |

## Outputs (under `results/`)
- `gwas/<dataset>.tsv`: summary statistics. PLINK 1.9 cohorts: `CHR SNP BP A1 A2 TEST NMISS BETA SE L95 U95 STAT P`
  (A1 = effect allele, BETA = log odds ratio). YUC (PLINK 2): `CHR SNP BP A1 A2 REF ALT ... A1_FREQ FIRTH? TEST OBS_CT
  BETA SE L95 U95 Z_STAT P ERRCODE`, positions GRCh38.
- `manhattan/<dataset>.manhattan.png`, `manhattan/<dataset>.stats.json` (N SNPs, cases, controls, lambda, lambda1000).
- `report/<dataset>.qc_gwas_report.xlsx`: per-step QC counts and the parameters used.
- `pca/<dataset>.covariates.txt` (FID IID PC1-PC3), `pca/<dataset>.selected_pcs.json`; per-stage `summary.json` files.

## Notes
- YUC: QC, relatedness and PCA run on the array genotypes; the association test runs on the imputed dosages of the
  individuals kept by QC. `--geno` and `--hwe` are not applied to the dosages; MAF >= 0.01 is. The YUC summary
  statistics are on GRCh38 and were lifted to GRCh37 by a separate step outside this pipeline.
- PLINK 2 `--glm` on a binary trait uses Firth regression as fallback (`FIRTH?` column) by default.
- `pca.variance_threshold` (0.80) is the pipeline's default PC selection; it is not used in the article runs, where
  `n_pcs: 3` is set for every cohort.
- Removed from the original repository because they do not feed the article: PCA plots, a P-value quick-look
  filter, a LocusZoom export, ad hoc utilities and the configs of other studies.
- The dataset keys keep the names of the original runs so the outputs match the recorded file names.
