# 01 Genotype QC and per-cohort GWAS

Code for the five Hispanic/Latino cohorts with individual-level genotypes (LAMR, MEX1, MEX2, CLM, YUC): the
cross-cohort duplicate removal, the per-cohort quality control, principal components and logistic association
test, and the move of the YUC summary statistics to GRCh37. Article sections: Methods "Genotyping,
imputation, and quality control" and "Association testing and meta-analyses"; Supplemental Methods "Individuals
excluded", "Variants analysed" and Table 1; per-cohort Manhattan
plots (Supplementary Figure 2a).

Imputation itself (TOPMed Imputation Server) is not part of this folder.

## Contents
| folder | what | used for |
|---|---|---|
| `pre_pipeline/duplicate_check/` | KING kinship across the five cohorts (duplicates / MZ twins, kinship > 0.354) | removing 43 individuals from MEX1 and 125 from MEX2 |
| `pipeline/` | Snakemake pipeline: variant/individual QC, LD pruning, relatedness, PCA, logistic GWAS with 3 PCs, Manhattan plots, QC report | per-cohort summary statistics (input of the meta-analyses), lambda, QC counts |
| `post_gwas/` | YUC summary statistics GRCh38 -> GRCh37 (positions only) | input of the meta-analyses |

## Order of execution
1. `pre_pipeline/duplicate_check`: run on the raw genotypes of all five cohorts; remove the reported duplicates
   from MEX (MEX1) and MEX123 (MEX2) with `plink2 --remove` (see `pre_pipeline/README.md`).
2. `pipeline`: run on LAMR, CLM, YUC and the deduplicated MEX1 and MEX2 (`pipeline/README.md`). Its summary
   statistics go to the meta-analysis step (YUC after liftover to GRCh37).
3. `post_gwas`: YUC summary statistics to GRCh37 (`post_gwas/README.md`).

The merged five-cohort panel for the ancestry analyses is built in `../08_ancestry/panel_build/`.

Each folder has its own README with inputs, software versions, commands, parameters and outputs. No genotype data,
sample lists or results are included.
