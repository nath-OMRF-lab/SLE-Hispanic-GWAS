# 09 Polygenic risk scores (PRSice2 and PRS-CSx, evaluated in held-out LAMR)

## What this step does in the article

Trains SLE polygenic risk scores on summary statistics that exclude the LAMR cohort and scores them in the LAMR genotypes (3,702 individuals after GWAS sample QC: 1,362 cases and 2,340 controls). It produces 18 models: 15 PRSice2 clumping-and-thresholding (C+T) models and 3 PRS-CSx models. Each model gets an AUC with a DeLong 95% CI and a Nagelkerke R2. For the 8 main models, the step also runs paired DeLong tests with Benjamini-Hochberg correction over the 28 pairs.

It feeds the Methods section "Polygenic risk score construction", the Results section "A multi-ancestry PRS performs best in the held-out LAMR cohort", Figure 3D, Table 8 and Supplementary Table ST9 (both sheets).

## Inputs

| Input | Format | Set in |
|---|---|---|
| Target genotypes (LAMR) | PLINK 1 `.bed/.bim/.fam`, hg19, rsIDs; `.fam` column 6 = phenotype (1 control, 2 case) | `configs/analysis.yml` `targets.LAMR.bed_prefix` |
| Evaluation sample list | PLINK `.fam` of the 3,702 QC-passed LAMR individuals (passed to PRSice as `--keep`; PRS-CSx scores are evaluated on it) | `targets.LAMR.eval_fam` |
| Training GWAS (15 bases) | Tab-separated summary statistics with chromosome, position, rsID, effect and other allele, beta (log OR), SE, P and N (per-SNP column or a fixed `n`). The column names for each file are mapped in the config. | `configs/data.yaml` |
| 1000 Genomes phase 3 (hg19) PLINK files for AMR, EUR and EAS | Used as the PRSice `--ld` clumping reference (AMR for LAMR) | `refpanels` |
| PRS-CSx LD panels | `ldblk_1kg_{amr,eur,eas}` folders and `snpinfo_mult_1kg_hm3`, from https://github.com/getian107/PRScsx (1000G, HapMap3 SNPs) | `prscs_prscsx.ld_ref_dir` |
| EUR HapMap3 SNP info | `ldblk_1kg_eur/snpinfo_1kg_hm3`, used to add rsIDs to the EURFIN file (step 00e) | `bases.eurfin.rsid_recover.ref_file` |
| Model list for the DeLong report | `configs/LAMR_requested_results.manifest.tsv` (8 main models; included) | rule `lamr_requested_report` |

The 15 training bases are:

- Hispanic/Latino cohorts: MEX1, MEX2, CLM and YUC.
- External cohorts: Bentham, Julia, Sakaue (`fin`) and Wang.
- EURFIN: the METAL meta-analysis of Bentham, Julia and Sakaue.
- Leave-LAMR-out meta-analyses:
  - METAL: Hispanic/Latino only; Hispanic/Latino + EUR; Hispanic/Latino + EAS; all 8 cohorts.
  - MR-MEGA: Hispanic/Latino + EUR; all 8 cohorts.

The meta-analyses come from the meta-analysis step of this repository. A base that contains the target cohort is excluded automatically (`component_cohorts`).

## Software

These are the versions used for the article (`configs/software.example.yml`):

- PRSice-2: v2.3.5 release binary (`PRSice_linux`) and its `PRSice.R` (reports 2.3.3). Download from https://github.com/choishingwan/PRSice/releases into `prsice/`.
- PRS-CSx: `git clone https://github.com/getian107/PRScsx software/PRScsx`. The commit was not recorded; it was cloned in July 2026.
- PLINK 1.90b3w.
- Python 3.10 with snakemake, pandas, numpy, pyyaml, scipy and h5py.
- R 4.4.1 with optparse, data.table, pROC, ggplot2, patchwork, scales, openxlsx, ggnewscale and multcompView.

The rules load software through environment modules (`module load`). Change the module names in `configs/software.yml`, or remove the `module load` lines if the tools are already on `PATH`.

## How to run

```bash
cp configs/analysis.example.yml configs/analysis.yml   # then edit the path/to/... values
cp configs/data.example.yaml    configs/data.yaml
cp configs/software.example.yml configs/software.yml
snakemake -n --cores 1                                  # dry run: 15 run_prsice + 3 merge_prscsx (66 per-chromosome PRS-CSx jobs)
./submit.sh --jobs 100                                  # SLURM (what the article used), or: snakemake --cores 8
```

Run the commands from this folder. The config loader (`utils/bioconfigme.py`) reads `configs/analysis.yml`, `configs/data.yaml` and `configs/software.yml`.

## Key parameters (article values)

| Parameter | Value |
|---|---|
| Target | LAMR, 3,702 individuals (1,362 cases, 2,340 controls); no covariates |
| PRSice2 clumping | r2 0.1, 250 kb, clump-p 1, LD from 1000G phase 3 AMR |
| PRSice2 P thresholds | 5e-8 to 0.5 in steps of 5e-5 (full scan, no fastscore); best-fit threshold reported; bar levels 5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.1-0.5, 1 |
| PRSice2 other | strand-ambiguous SNPs removed, no permutation, `--seed 12345` |
| PRS-CSx | 1000G LD panels; phi learnt from the data; 2,000 iterations, 1,000 burn-in, thin 5, seed 12345; `--meta=True` |
| PRS-CSx models | AMR+EUR, AMR+EAS, AMR+EUR+EAS (AMR = METAL of MEX1, MEX2, CLM, YUC; EUR = EURFIN; EAS = Wang) |
| PRS-CSx combination | per-population posterior scores standardized and combined with weights from a logistic regression in the target (`scripts/fit_prscsx_weights.R`, label "phi,validation-weighted") |
| AUC | pROC, 95% CI by DeLong |
| R2 | Nagelkerke R2 of the score (null model = intercept only); 95% CI by 1,000 bootstrap resamples (seed 12345); liability-scale R2 with population prevalence K = 0.001 |
| Model comparison | paired DeLong tests (pROC `roc.test`) between the 8 main models; Benjamini-Hochberg over the 28 pairs |

## Outputs

These paths are under `results/`:

- `01_prsice/LAMR_vs_<base>/`: PRSice output (`.summary`, `.best`, `.prsice`, `.snp`) and `.evaluated.summary` (AUC, R2 and their CIs).
- `01c_prscsx/LAMR_prscsx_<group>/`: SNP weights, `.profile`, `.stacking_weights.tsv` and `.summary`.
- `02_target_summary/LAMR.summary_table.tsv`: one row per model (18 rows).
- `03_final_report/prs_summary_report.xlsx`: all models. This is the source of the ST9 detail sheet.
- `03_final_report/LAMR_PRSice_PRScsx_results.xlsx`: the 8 main models. Its `DeLong` sheet has the paired tests, `DeLong_P` and `DeLong_P_BH`. This is the source of the ST9 "Pairwise DeLong" sheet and Figure 3D. The step also writes PNG summary plots.

## Notes

- **Removed from the working pipeline.** The PRS-CS, LDpred2 and SNP-weight report rules, and the EUR-pooled `eur_nolamr_metal` base, were not used for the article and are left out. `methods.prscs` and `methods.ldpred2` must stay `false`. `utils/bioconfigme.py` is unchanged and still contains the switches for those methods.
- **Model manifest.** The working copy's model manifest also listed three PRS-CS models, which gave 55 DeLong pairs. The article applies BH within the 28 pairs of its 8 main models, so the manifest here holds only those 8. The DeLong P values do not depend on which other models are in the manifest.
- **Tuning in the target cohort.** The PRSice best-fit threshold and the PRS-CSx combination weights are both chosen in LAMR, the cohort the scores are evaluated in. No separate tuning sample was used.
- **Changes to the code.** Two small edits were made, and no computation changed. Rule `merge_prscsx` now declares its `.profile` and `.stacking_weights.tsv` outputs, which the script always wrote. Rule `lamr_requested_report` now reads the model list, the R module and the evaluation `.fam` from the configs instead of hard-coded paths.
- **Manifest paths.** The manifest uses `results/...` paths. If you change `results_dir`, edit the manifest too.
