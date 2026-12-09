# SLE GWAS in Hispanic/Latino populations: analysis code

Code for the article:

> Alsamman A, Ramírez-Bello J, Anaya J-M, …, Alarcón-Riquelme ME, Nath SK. Genome-wide association and local-ancestry
> analysis of systemic lupus erythematosus in Hispanic/Latino populations [working description]. Manuscript submitted (2026).
> The article title, journal and DOI will be added on publication.

Project page: https://nath-omrf-lab.github.io/sle-hispanic-gwas.html

The repository holds the code that produced the article's results, one folder per analysis step, in the order
they were run. It contains **no data**: no genotypes, summary statistics, sample lists or results. Each folder's
README lists the inputs it needs (formats and columns), the software and versions, the exact command, and the
parameters used in the article.

| Step | Folder | What | Article |
|---|---|---|---|
| 1 | [`01_genotype_qc_and_gwas`](01_genotype_qc_and_gwas) | Cross-cohort duplicate removal; per-cohort QC, PCA (3 PCs) and logistic GWAS (Snakemake); YUC summary statistics to GRCh37 | Methods: genotyping, QC, association; Table 1 |
| 2 | [`02_summary_statistics_imputation_fizi`](02_summary_statistics_imputation_fizi) | FIZI imputation of lead variants missing from external cohorts, and the recomputed meta-analyses | Supplemental Methods: imputation sensitivity |
| 3 | [`03_meta_analysis`](03_meta_analysis) | Allele harmonisation; METAL and MR-MEGA for the 5 Hispanic/Latino cohorts and for all 9 cohorts; leave-one-out runs; PRS training meta-analyses | Methods: meta-analyses; Figure 2 |
| 4 | [`04_locus_definition_and_novelty`](04_locus_definition_and_novelty) | Locus definition (LD clumping and merging); check of novel loci against earlier reports | Methods: locus definition and novelty |
| 5 | [`05_fine_mapping`](05_fine_mapping) | Multi-ancestry fine-mapping with SuSiEx (Snakemake) | Results: fine-mapping; ST7 |
| 6 | [`06_coloc`](06_coloc) | Per-gene colocalisation with 15 eQTL datasets | Table 3 |
| 7 | [`07_sce2g_magma`](07_sce2g_magma) | scE2G enhancer-gene window scan | Figure 4 |
| 8 | [`08_ancestry`](08_ancestry) | Merged genotype panel; ADMIXTURE; SHAPEIT5 + RFMix local ancestry; Tractor ancestry-aware association | Figure 3B/C; ST10, ST11 |
| 9 | [`09_polygenic_risk_scores`](09_polygenic_risk_scores) | PRSice2 and PRS-CSx models, evaluated in held-out LAMR (Snakemake) | Figure 3D; ST9 |
| 10 | [`10_heritability`](10_heritability) | GCTA GREML, LDSC heritability and genetic correlation (Snakemake) | Table 7 |

## Data
Individual-level genotypes of the Hispanic/Latino cohorts are not shareable through this repository. The external
summary statistics (Bentham et al. 2015, Julià et al. 2018, Sakaue et al. 2021, Wang et al. 2021) and the reference
resources (1000 Genomes Phase 3, HGDP + 1000 Genomes, eQTL datasets, scE2G links, LDSC scores) are available from
their original sources, which are cited in the article and named in each folder's README.

## Running
The pipelines were run on a SLURM cluster (Linux). Set the paths in each folder's `*.example.yaml` / `*.example.yml`
configs (copy without `.example`), then use the command in that folder's README. Genome build is GRCh37 throughout,
except where a README says otherwise.

## Citation and licence
If you use this code, please cite the article above. Code released under the MIT licence (`LICENSE`); third-party code
kept here (e.g. Tractor's `extract_tracts.py`) keeps its original licence and attribution.
