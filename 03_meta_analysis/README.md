# 03 Meta-analysis (METAL and MR-MEGA)

## What it does in the article

Combines the per-cohort GWAS summary statistics into the article's meta-analyses (Methods, "Association testing and
meta-analyses"; Supplemental Methods, "Cross-ancestry meta-analysis"):

- **His-METAL / His-MR-MEGA**: the five Hispanic/Latino cohorts (LAMR, MEX1, MEX2, CLM, YUC), variants present in at
  least three cohorts, MR-MEGA with two axes of genetic variation (Tables 1-2, Figure 2, the His-METAL loci).
- **METAL-9 / MR-MEGA-9**: the five cohorts plus Bentham, Julià, Sakaue and Wang, variants present in at least two
  cohorts, MR-MEGA with three axes (Table 2, Figure 2, the 107-locus list; Tables SM1 and SM2 of the Supplemental
  Methods come from this run's harmonization log and axes).
- **MR-MEGA at incompletely covered variants**: MAP4K2 (six cohorts that carry the lead variant) and rs1362581 near
  N4BP1 (seven cohorts); reported in the Supplemental Methods and the imputation-sensitivity supplementary table.
- **Leave-one-cohort-out His-METAL** (five runs; Supplemental Table ST1). The run without LAMR is also the
  leave-LAMR-out meta-analysis used for the genetic correlation with LAMR.
- **PRS training meta-analyses without LAMR** (AMR + EUR, AMR + EAS, AMR + EUR + EAS), used by the PRS step.

The LocusZoom-format exports of His-METAL, METAL-9 and MR-MEGA-9 are the input of locus definition (LD clumping).

## Inputs

1. **Summary statistics**, one tab-separated file per dataset, GRCh37. The columns are mapped per dataset in
   `config/data.yaml` (`columns:`); each file needs a variant ID (rsID, used to match variants across datasets),
   chromosome, position, effect allele, other allele, effect-allele frequency, beta (log OR), standard error,
   P-value and optionally a per-variant N. The example lists the nine datasets of the article with their published
   case and control numbers.
   - The five Hispanic/Latino cohorts: the output of the per-cohort GWAS step (logistic regression with 3 PCs).
   - Bentham et al. 2015, Julià et al. 2018, Sakaue et al. 2021 (European SLE GWAS; dataset key `fin`) and
     Wang et al. 2021 (East Asian): the published summary statistics.
2. **Reference panels** (PLINK .bed/.bim/.fam, GRCh37): the 1000 Genomes Phase 3 panel that every dataset is aligned
   to (`reference_panel`), and the 1000 Genomes EUR, AMR and EAS super-population panels (`population_panels`), used
   to fill Wang's missing allele frequencies and to check strand-ambiguous variants.
3. **Software**: paths in `config/software.yaml` (default `bin/plink`, `bin/metal`, `bin/MR-MEGA`).

### Bentham and Julià allele frequencies

In the Bentham and Julià files the column labelled as the effect-allele frequency gives the frequency of the other
allele, so one minus the reported value is used (Supplemental Methods, "Allele frequencies"). Before running:

```bash
python scripts/fix_eaf_bentham_julia.py --in path/to/bentham.tsv --out path/to/bentham_eafcorrected.tsv
```

and point `bentham_eaffix.path` at the output. For Julià no file change is needed: the file also has an
`other_allele_freq` column, which holds the effect allele's frequency, and `julia_eaffix` maps `eaf` to it.
Betas and standard errors are not changed.

## Software and versions

- Snakemake, Python 3 with pandas, numpy, scipy and PyYAML
- METAL release 2020-05-05
- MR-MEGA v0.2
- PLINK v1.9 (allele and frequency look-ups in the reference panels)

## How to run

```bash
cp config/data.example.yaml     config/data.yaml        # then edit the path/to/... entries
cp config/analysis.example.yaml config/analysis.yaml
snakemake --cores 4                                     # every target in config/analysis.yaml
```

One target only, for example the nine-cohort run (rule outputs are absolute paths, so give absolute targets):

```bash
snakemake --cores 4 "$PWD/results/all9_3pc_min2_v2/done/pvalue_recalc.done" \
                    "$PWD/results/all9_3pc_min2_v2/done/pvalue_recalc_metal.done"
```

The leave-one-cohort-out targets are METAL only; run them with their METAL targets:

```bash
snakemake --cores 4 $(for t in hisp_loo_no_lamr hisp_loo_no_mexded hisp_loo_no_mex123 hisp_loo_no_clm hisp_loo_no_yuc; \
                      do echo "$PWD/results/$t/done/pvalue_recalc_metal.done"; done)
```

## Key parameters (article values)

| Setting | Value | Where |
|---|---|---|
| METAL | SCHEME STDERR (fixed effects, inverse variance), GENOMICCONTROL OFF, ANALYZE HETEROGENEITY | `scripts/run_metal.py` |
| MR-MEGA | `--pc <pc_count> --precalculated`, axes computed first by MR-MEGA's MDS (`mds_axes`); no `--gc` / `--gco` | `scripts/run_mrmega.py`, `scripts/compute_mds_axes.py` |
| P-values | recomputed from the chi-square statistics (MR-MEGA's own lose precision below about 1e-16) | `scripts/recalculate_pvalues*.py` |
| Sample size | effective N = 4 / (1/cases + 1/controls) | `sample_size_mode: effective_n` |
| His-METAL / His-MR-MEGA | 5 cohorts, variants in >= 3 cohorts, 2 axes | target `hisp_yuc_3pc_min3` |
| METAL-9 / MR-MEGA-9 | 9 cohorts, variants in >= 2 cohorts, 3 axes | target `all9_3pc_min2_v2` |
| Allele harmonization | aligned to 1000 Genomes Phase 3 (direct, allele exchange with sign reversal, strand flip, or both); other alleles excluded | `scripts/lib/harmonize.py` |
| Strand-ambiguous variants | kept (`drop_ambiguous: false`); in the 9-cohort and PRS runs checked by frequency (`ambiguous_strand: resolve_eaf`, MAF <= 0.4); a cohort with > 1% opposite-strand calls has them flipped and its ambiguous variants with MAF > 0.4 removed (only Bentham, 2.3%) | config + `scripts/lib/harmonize.py` |
| Bentham / Julià EAF | 1 - reported | `scripts/fix_eaf_bentham_julia.py`, `julia_eaffix` column map |
| Wang EAF | from the 1000 Genomes EAS panel | `eaf_from_ref_panel: true` |
| MAP4K2 MR-MEGA | five Hispanic/Latino cohorts + Sakaue, 3 axes | target `men1_stable_mrmega` |
| rs1362581 MR-MEGA | all cohorts except Bentham and Julià, 3 axes | target `n4bp1_stable_mrmega` |
| Leave-one-out | His-METAL settings, one cohort removed | targets `hisp_loo_no_*` |
| PRS training (no LAMR) | AMR + EUR (>= 2 cohorts, 2 axes), AMR + EAS (>= 2, 2 axes), AMR + EUR + EAS (>= 5, 3 axes) | targets `*_pal_nolamr_clean` |

Genomic control is not applied to the meta-analyses; lambda_GC and lambda_1000 reported in the article are computed
from the result files afterwards.

## Outputs (per target, under `results/<target>/`)

| Path | Content |
|---|---|
| `pvalue_recalc_metal/metal.recalculated.result` | METAL results (effect, SE, Cochran's Q, I2, direction) with recomputed P |
| `pvalue_recalc/mrmega.recalculated.result` | MR-MEGA results (association, ancestry-correlated and residual heterogeneity) with recomputed P |
| `pvalue_recalc*/*.simple.tsv.gz` | compact copies of the two result files |
| `mds_axes/axes.tsv`, `mds_axes/explained_variance.tsv` | the MR-MEGA axes per cohort and their share of variation (Table SM2) |
| `logs/analysis_harmonize.log` | per-cohort harmonization counts (Table SM1) |
| `locuszoom/metal.locuszoom.tsv`, `locuszoom/mrmega.locuszoom.tsv` | LocusZoom-format exports, input of locus definition |
| `analysis_mrmega_input/` | the harmonized per-cohort inputs (also read by `02_summary_statistics_imputation_fizi/post_imputation`) |

## Notes

- Source: the `mrmegask` Snakemake pipeline. The article's nine-cohort and PRS runs use the strand check for
  ambiguous variants (`ambiguous_strand: resolve_eaf`), so this copy is taken from the pipeline commit that added it
  (the commit after the one recorded for the first runs); targets without `ambiguous_strand` behave as before.
- Only the steps whose outputs the article used are kept. Hit tables, Manhattan and PCA plots and the QC report of
  the full pipeline are left out; `significant_pvalue_threshold` and the `resources:` entries in
  `config/software.yaml` are still read by the config loader but not used by any kept step.
- Only the `common` filter is available for the axis variant set in this copy (all article targets use it).
- Target and dataset names are those of the original runs (for example `mex_dedup_v2_3pc` = MEX1 with cross-cohort
  duplicates removed, `fin` = Sakaue et al. 2021); the comments in the example configs give the article names.
- The PRS targets use the per-cohort GWAS entries `mex_dedup_v2`, `mex123_dedup_v2`, `clm` and `yuc`, as configured
  in the original runs (not the `*_3pc` entries).
- No data are included. The external summary statistics are available from their publications.
