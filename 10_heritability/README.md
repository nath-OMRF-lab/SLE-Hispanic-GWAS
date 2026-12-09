# 10 SNP heritability and genetic correlation (GCTA GREML, LDSC)

## What this step does in the article

This step estimates SNP heritability for each ancestry group:

- For the Hispanic/Latino cohorts, GCTA GREML on their merged genotypes, on the observed scale and on the liability scale with population prevalence K = 0.01%.
- For Bentham, Julia, Sakaue and Wang, LD score regression (LDSC) with ancestry-matched baseline-LD scores. The same runs give the LDSC intercept and ratio for these cohorts and for His-METAL.

It also estimates the genetic correlation (rg) of SLE between LAMR and each other Hispanic/Latino cohort, and between LAMR and their leave-LAMR-out meta-analysis, by bivariate LDSC with LD scores computed here from the 1000 Genomes admixed American (AMR) samples.

It feeds the Results section "SNP heritability across ancestries", Table 7, Supplementary Table ST5 (sheets "Heritability Inflation" and "Genetic correlation"), Supplementary Methods Table SM3 and the LDSC intercept in Results paragraph 1.

## Inputs

| Input | Format | Set in |
|---|---|---|
| Summary statistics (11 traits) | Tab-separated, with chromosome, position, rsID, effect and other allele, beta (log OR), SE, P and N (per-SNP column or a fixed `n`). Column names are mapped per file. | `configs/data.yaml` |
| LDSC reference files | Expected under `resources/ldscores/<panel>/` with three items per panel: `<panel>_ldscores/` (`{1..22}.l2.ldscore.gz`, `.l2.M`, `.l2.M_5_50`), `<panel>_weights/` and `w_hm3.snplist` (LDSC HapMap3 list: SNP A1 A2) | fixed layout, see below |
| 1000G phase 3 AMR genotypes | `resources/refpanel/g1000_amr.{bed,bim,fam}` (347 individuals, hg19) | rule 12 |
| Genetic map | `resources/genetic_map/genetic_map_chr{1..22}_combined_b37.txt` (1000G phase 1, hg19) | `covldsc_defaults.genetic_map_dir` |
| Per-cohort genotypes for GREML | PLINK `.bed/.bim/.fam` of LAMR, MEX1, MEX2, CLM and YUC (hg19, after cross-cohort duplicate removal); `.fam` column 6 = case/control | environment variables of `scripts/build_hisp_yuc_gcta_panel.sh` |

LDSC panels:

- `euro`: 1000G phase 3 EUR baseline-LD v2.2 (97 annotations) with the matching weights. Download from https://zenodo.org/records/10515792 (formerly the Alkes group LDSCORE site).
- `eas`: 1000G phase 3 EAS baseline-LD v2.2 with the matching weights, from the same source.
- `amr`: computed by rule 12. Place the same `w_hm3.snplist` in `resources/ldscores/amr/`.

`w_hm3.snplist` comes from the LDSC resources and must be present in each of `euro/`, `eas/` and `amr/`.

## Software

These are the versions used for the article (`configs/software.example.yml`):

- LDSC v1.0.1 under Python 2.7.17. Run `git clone https://github.com/bulik/ldsc ldsc` in this folder.
- GCTA 1.26.0 (binary `gcta`).
- PLINK 1.90b3w and PLINK 2.00a3.3.
- Python 3.10 with snakemake, pandas, numpy and pyyaml.
- R 4.4.1 with data.table, for rule 02.

The rules load tools through environment modules (`module load`). Change the module names in `configs/software.yml`.

## How to run

Run the commands from this folder:

```bash
cp configs/analysis.example.yml configs/analysis.yml
cp configs/data.example.yaml    configs/data.yaml       # then edit the path/to/... values
cp configs/software.example.yml configs/software.yml

# 1. AMR LD scores (must exist before the main Snakefile can be parsed)
snakemake -s rules/12_amr_ldscores.smk --cores 4 results/log/amr_ldscores/ready.done

# 2. GREML genotype panel: merge, MAF, KING filter, 10 PCs
LAMR_BFILE=path/to/LAMR CLM_BFILE=path/to/CLM MEX1_BFILE=path/to/MEX1 \
MEX2_BFILE=path/to/MEX2 YUC_BFILE=path/to/YUC GENETIC_MAP_DIR=resources/genetic_map \
  bash scripts/build_hisp_yuc_gcta_panel.sh

# 3. LDSC h2, rg and GCTA GREML
snakemake -n --cores 1          # dry run
./submit.sh --jobs 20           # SLURM, or: snakemake --cores 8
```

For the article, step 3 was run in three parts with explicit targets:

- GREML: `./submit.sh --snakefile rules/13_gcta_greml.smk results/13_gcta/h2/hisp_yuc_gcta.h2.done`
- LDSC h2: the `results/05_h2/<trait>.h2.done` files.
- rg: the `results/06_rg/<pair>.rg.done` files.

`rule all` collects the same targets.

## Key parameters (article values)

| Parameter | Value |
|---|---|
| LDSC input QC | HapMap3 SNPs; strand-ambiguous SNPs removed; alleles aligned to the LD-score SNP list; chr6:25-34 Mb removed; chi2 > 80 removed; `munge_sumstats` with MAF > 0.05 |
| LD scores | His-METAL and rg: AMR scores from 347 1000G AMR individuals, `ldsc --l2`, 1 cM window, HapMap3 SNPs, no annotations, also used as weights (two-step estimator, cutoff chi2 30). Bentham, Julia, Sakaue: EUR baseline-LD v2.2. Wang: EAS baseline-LD v2.2 (one-step estimator) |
| N for munging | per-SNP N, or a fixed N: His-METAL effective N 7,568; Sakaue 482,911; leave-LAMR-out meta effective N 4,075 |
| Liability scale | h2_liab = h2_obs K^2(1-K)^2 / [z^2 P(1-P)], with K = 0.01%. Also swept from 0.01% to 1% in steps of 0.01%. P = sample case fraction (Bentham 0.367, Julia 0.373, Sakaue 0.0013, Wang 0.334, GREML sample 0.348) |
| GREML panel | 5 cohorts merged on shared variants (intersection), MAF >= 0.01, KING kinship > 0.0884 removed (8,529 individuals: 2,965 cases / 5,564 controls) |
| GREML model | GRM from the HapMap3 SNPs of the panel (135,968); `gcta --reml`; phenotype = case/control; 10 PCs (`plink2 --pca 10`) as `--qcovar` |
| rg | bivariate LDSC: LAMR vs MEX1, MEX2, CLM, YUC and their METAL meta-analysis. Inputs are the per-cohort GWAS with 3 PCs. AMR LD scores serve as reference and weights. |

## Outputs

These paths are under `results/`:

- `05_h2/<trait>.h2.results`: observed h2, SE, intercept, lambda GC, mean chi2, ratio and SNP count. Each trait also gets `<trait>.h2_liability_sweep.tsv` (liability h2 for each K).
- `06_rg/<a>_vs_<b>.rg.tsv`: rg, SE, Z, P, the second trait's h2 and intercept, and the genetic covariance intercept. The SNP count is in `<a>_vs_<b>.rg.log`.
- `13_gcta/h2/hisp_yuc_gcta.h2.results` and `hisp_yuc_gcta.h2_liability_sweep.tsv`, plus the GCTA `.hsq` file.
- `log/amr_ldscores/ready.done`: written when the AMR LD scores are complete. The scores themselves are in `resources/ldscores/amr/amr_ldscores/`.

## Notes

- **His-METAL LDSC run.** This run (`hisp_yuc_metal_ldsc`) supplies only the intercept, ratio, lambda GC and mean chi2. Its LDSC h2 (1.16, above 1) is not used. The Hispanic/Latino heritability comes from GREML.
- **h2 for the rg inputs.** The rg rule requires an LDSC h2 run for every rg input (`*_3pc` traits). Those h2 values are not reported.
- **Prevalence values in rg.** Rule 06 takes `samp_prev` and `pop_prev` from the first entry of `target_analysis` (0.5 and 0.0001). rg does not depend on them.
- **Removed from the working pipeline.** The cov-LDSC (rule 11), Popcorn, Pearson-correlation, Z2-diagnostic and summary-report rules, and the earlier datasets, were not used for the article and are left out. The folder name `results/11_covldsc/` in the GREML paths is historical; cov-LDSC is not run.
- **HLA window.** `scripts/munge_sumstats.sh` removes chr6:25-34 Mb, its built-in default. The working config also had `hla_start: 28000000`, but the rules kept here never read that value.
- **Changes to the code.** Only `scripts/build_hisp_yuc_gcta_panel.sh` was edited. Its hard-coded input paths now come from environment variables, and no step changed.
