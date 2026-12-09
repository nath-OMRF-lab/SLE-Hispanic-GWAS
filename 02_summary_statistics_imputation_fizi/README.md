# 02 Summary-statistics imputation (FIZI)

## What it does in the article

Imputes lead variants of Hispanic/Latino-dominated loci that are absent from external cohorts' summary statistics,
then refits the nine-cohort meta-analyses with the imputed values as a sensitivity analysis (Supplemental Methods,
"Cross-ancestry meta-analysis: imputation of missing lead variants"; Results, MAP4K2 paragraph; the
imputation-sensitivity supplementary table). Variants imputed: rs11231874, the proxy of the C/G MAP4K2 lead variant
rs2301564, into Bentham, Julià and Wang (chr11:54.5-74.5 Mb); rs1362581 (Loc-91, near N4BP1) into Bentham and Julià
and rs9938606 (ZNF423) into Julià (chr16:39-59 Mb).

The folder has two parts:

1. the Snakemake pipeline (steps 01, 02, 03, 05) that runs FIZI per cohort and region and filters the output;
2. `post_imputation/`: the scripts that turn the filtered FIZI output into the reported numbers.

## Inputs

- **Summary statistics** of each cohort to impute into (tab-separated, GRCh37), with **correctly labelled effect and
  other alleles** (see "Allele labels" below). Columns are found by name (case-insensitive): chromosome
  (`chrom`/`chr`/`chromosome`), position (`pos`/`position`/`bp`/`base_pair_location`), effect allele
  (`ea`/`effect_allele`/`effectallele`/`a1`/`alt`), other allele (`nea`/`other_allele`/`otherallele`/`a2`/`ref`),
  `beta`, standard error (`se`/`standard_error`/`stderr`), P (`p`/`pval`/`pvalue`/`p_value`).
- **Regions**: `inputs/regions_3loci.txt` (tab-separated `chr start end`, one region per line; region IDs r0001,
  r0002 follow the line order).
- **Reference panels**: 1000 Genomes Phase 3 PLINK .bed/.bim/.fam (GRCh37) of each cohort's ancestry, EUR for
  Bentham and Julià, EAS for Wang.
- For `post_imputation/`: the results of `03_meta_analysis` (targets `all9_3pc_min2_v2`, `hisp_yuc_3pc_min3`,
  `men1_stable_mrmega`, `n4bp1_stable_mrmega`) and the METAL and MR-MEGA executables.

## Software and versions

- FIZI 0.7.1 (pyfizi), run through `scripts/fizi_impute_indels.py` (see Notes)
- PLINK 1.90b3w (reference-panel allele frequencies)
- Snakemake, Python 3 with pandas and scipy; openpyxl for `build_imputation_table.py`
- METAL release 2020-05-05 and MR-MEGA v0.2 (`post_imputation/`)
- SLURM with environment modules; `submit.sh` loads `python/3.7.0` and the rules load `fizi/0.7.1` and
  `plink2/1.90b3w` (module names of the cluster used; change them in `submit.sh` and `configs/analysis.yml`)

## How to run

```bash
cp configs/analysis.example.yml configs/analysis.yml     # then edit the path/to/... entries
export SLURM_PARTITION=<your_partition>
bash steps.sh                                             # steps 01, 02, 03, 05 in order
```

One step: `./submit.sh --snakefile rules/03_impute_fizi.smk --jobs 6`. Each step is its own Snakefile and reads the
previous step's outputs, so they must run in order.

Then, from `post_imputation/`:

```bash
M=../../03_meta_analysis/results
F=../results_3loci/05_filter_fizi
python recompute_3loci.py        --meta-dir $M/all9_3pc_min2_v2 --fizi-dir $F --metal path/to/metal --mrmega path/to/MR-MEGA --out out
python men1_sensitivity_combos.py --meta-dir $M/all9_3pc_min2_v2 --fizi-dir $F --metal path/to/metal --mrmega path/to/MR-MEGA --out out
python build_imputation_table.py --meta-root $M --fizi-dir $F --recompute out/3loci_results.tsv --out out/Imputation_Sensitivity_3loci.xlsx
```

## Key parameters (article values)

| Setting | Value |
|---|---|
| FIZI | version 0.7.1; 250 kb windows, 250 kb buffer, `min_prop` 0.1, ridge term 0.1 |
| Reference panel | 1000 Genomes Phase 3, EUR (Bentham, Julià) or EAS (Wang) |
| Regions | chr16:39,000,000-59,000,000 (r0001), chr11:54,500,000-74,500,000 (r0002) |
| Filter (step 05) | R2.BLUP >= 0.6; reference-panel MAF >= 0.001; abs(Z) <= 37; A/T and C/G variants dropped; observed rows kept |
| Z to BETA / SE | SE = 1 / sqrt(2 EAF (1 - EAF) Neff), BETA = Z x SE; EAF from the reference panel for the effect allele; Neff = 4 / (1/cases + 1/controls) |
| Sample sizes given to FIZI | Bentham 10,995, Julià 2,431, Wang 12,653 |
| Refit | METAL SCHEME STDERR, GENOMICCONTROL OFF, P = 2 norm.sf(abs(Z)); MR-MEGA `--pc 3 --precalculated` on the nine-cohort run's axes |

## Outputs

Pipeline (`<results_dir>/`, `results_3loci` in the example):

| Path | Content |
|---|---|
| `01_extract_regions/<cohort>/<region>.tsv` | the cohort's rows in the region |
| `02_harmonize/<cohort>/<region>.tsv` | rows aligned to the reference panel |
| `03_impute/<cohort>/<region>.imputed.sumstat` | FIZI output (TYPE = gwas for observed, imputed for imputed; Z, R2.BLUP, NEFF) |
| `05_filter_fizi/<cohort>/<region>.filtered.tsv.gz` | filtered rows with EAF / MAF from the panel (CHR SNP BP A_EFFECT A_ALT TYPE Z R2.BLUP NEFF P EAF AAF MAF NCHROBS) |

`post_imputation/out/`:

| File | Content |
|---|---|
| `3loci_results.tsv` | per variant: METAL-9 and MR-MEGA-9 with the imputed cohorts added, and the imputed Z, R2, EAF per cohort; the run first checks that the observed rows reproduce the reported METAL-9 and MR-MEGA-9 P-values and stops if not |
| `men1_sens_{benthamjulia,wang,benthamjuliawang}.tsv` | rs11231874 with each combination of imputed cohorts |
| `Imputation_Sensitivity_3loci.xlsx` | per-dataset table: status, R2.BLUP, N, EAF, OR, P, gnomAD frequencies, and the meta-analysis rows |

## Allele labels

The input summary statistics must have correctly labelled effect and other alleles. The published values were
produced from copies of the Bentham and Julià files whose effect/other allele labels were swapped, corrected
afterwards by negating the imputed Z (SIGN_FIX = -1). With correctly labelled input, as required here, no correction
is applied; the results are identical. Accordingly `SIGN_FIX` is 1 for every cohort in `recompute_3loci.py`,
`men1_sensitivity_combos.py` and `build_imputation_table.py`.

## Notes

- `scripts/fizi_impute_indels.py` reproduces the `fizi impute` command loop but keeps indel reference variants,
  which the FIZI command line drops; for SNP-only panels it behaves as `fizi impute`. A/T and C/G SNPs are still
  excluded, which is why rs9938606 (C/G) could not be imputed into Julià and why the MAP4K2 lead rs2301564 was
  replaced by its proxy rs11231874.
- `scripts/build_fizi_sumstats.py` replaces `fizi munge`, whose genome-wide check that the median signed statistic
  is near 0 fails silently for a single region.
- In the article run the reference panels also carried 1000 Genomes indels in chr16:45.96-47.96 Mb, added for a
  separate indel imputation; that interval lies inside region r0001.
- The original pipeline also had optional ssimp imputation and diagnostic comparison steps (04, 06); they did not
  produce article numbers and are not included.
- No data or reference panels are included.
