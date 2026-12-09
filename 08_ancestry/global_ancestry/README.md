# Global ancestry (ADMIXTURE)

## What it does in the article
Estimates the global ancestry of the 8,484 Hispanic/Latino individuals with unsupervised ADMIXTURE at K = 4 (one
component per continental reference group), with supervised ADMIXTURE at K = 3 as a check, on their genotypes merged
with the >95%-pure HGDP + 1000 Genomes reference panel, and computes the reference PCA and pairwise Hudson Fst between
the reference populations. Feeds Methods "Global ancestry", the Supplemental Methods and Results on cohort ancestry
(mean AMR fraction per cohort, case-control tests, supervised vs unsupervised agreement), Supplementary Figure S1,
Supplementary Table ST2, Supplementary Figure S3 (reference PCA) and Supplementary Table ST3 (Fst).

## Inputs
Set in `config/analysis_hisp_fullyuc_admixture.yml` (copy of `config/analysis_hisp_fullyuc_admixture.example.yml`):
- `cohort.plink_prefix`: merged five-cohort genotype panel, PLINK 1 binary, GRCh37 (8,484 individuals of the association
  analyses; built upstream).
- `cohort.keep`: FID IID of the 8,484 individuals.
- `cohort.sample_cohort`: FID IID cohort (tab-separated, no header).
- `reference.sample_map`: `sample group` (group AMR / EUR / AFR / EAS) for the 811 reference individuals. The same
  directory must hold one `<population>.samples.txt` per population (sample ID in column 1), used to label populations.
- `reference.vcf_pattern`: per-chromosome reference VCFs (HGDP + 1kGP, hg19) of the 811 individuals.
- `reference.pop_cluster`: `FID IID population` of the 811 reference individuals (for Fst).
- For `global_ancestry_gwas8484.py`: the per-cohort PLINK `.eigenvec` files of the association analyses (FID IID in
  the first two columns), which give each study individual's cohort (file names in the script's `EIGC`).

The reference individuals are those with > 95% of their own continental ancestry in an earlier unsupervised ADMIXTURE
run (K = 4, 889 HGDP/1kGP individuals with the LAMR, MEX1, MEX2 and CLM genotypes);
`scripts/build_pure_reference_panel.py` applies that threshold to the per-sample proportions of that run.

## Software
- ADMIXTURE 1.3.0
- PLINK 1.90b3w (`PLINK19`, default `plink`) and PLINK 2.00a3.3lm (`PLINK2`, default `plink2`)
- Python 3.10 with numpy, pandas, scipy, statsmodels, pyyaml (openpyxl for `build_pure_reference_panel.py`)
- SLURM (`sbatch`)

## How to run
From a working directory that holds `config/analysis_hisp_fullyuc_admixture.yml`:
```bash
export CODE_DIR=path/to/08_ancestry/global_ancestry
# 1. inputs (QC, merge with the references, LD pruning, thinning, supervised input), then 50 ADMIXTURE runs
bash $CODE_DIR/scripts/submit_all.sh
# 2. after prepare_inputs: reference PCA, Hudson Fst, missingness
WORK_DIR=$(pwd) sbatch $CODE_DIR/scripts/reference_only.sbatch
# 3. after all ADMIXTURE runs have admixture.done: ancestry fractions and tests
python -X utf8 $CODE_DIR/scripts/global_ancestry_gwas8484.py --work-dir . \
    --cohort-eigenvec-dir path/to/cohort_pca --out-dir global_ancestry_tables
```
Reference panel selection (once, before everything else; input = the per-sample proportions workbook of the earlier
K = 4 run, sheet `Per_Sample_Proportions`, columns `IID SOURCE GROUP Subpopulation AFR AMR EAS EUR`):
```bash
python $CODE_DIR/scripts/build_pure_reference_panel.py --xlsx ADMIXTURE_K4_summary.xlsx \
    --purity-threshold 0.95 --out combined.pure95.panel.tsv
```

## Key parameters (article values)
| Parameter | Value | Where |
|---|---|---|
| Study QC | autosomal biallelic SNPs, missing rate <= 0.05, MAF >= 0.01 | config `qc` |
| A/T and C/G SNPs | kept only when allele letters and frequencies fit the AMR/EUR/AFR references | `ref_amb_check.py` |
| LD pruning | r2 < 0.2, 50 kb window, step 1 | config `prune` |
| Thinning | 250,000 evenly spaced SNPs | config `prune.target_snps`, `select_admixture_prune_snps.py` |
| Unsupervised K | 2 to 5, 10 replicates each; K = 4 used | config, `--fixed-k 4` |
| Supervised | K = 3, AMR/EUR/AFR references fixed via `.pop`, EAS references removed, 10 replicates | config |
| Seed | 42 + replicate (1-10) | `run_admixture_array.sbatch` |
| Cross-validation | `--cv=5` on replicate 1 of each K | `run_admixture_array.sbatch` |
| Replicate used | highest log-likelihood | `global_ancestry_gwas8484.py` |
| Component to group | reference group with the highest mean; same-group components summed | `global_ancestry_gwas8484.py` |
| Reference purity | own-group fraction > 0.95 | `build_pure_reference_panel.py` |
| Fst | PLINK 2 `--fst CATPHENO method=hudson`, 11 reference populations, SNPs of the merged QC set | `reference_only.sbatch` |

## Outputs
- `results_hisp_fullyuc_admixture/pruned/admixture_input.*`, `supervised_input/*`, `admixture_{unsupervised,supervised}/K*/rep*/k*.Q` (ADMIXTURE)
- `results_hisp_fullyuc_admixture/reference_only/reference_pca.*` (Figure S3), `reference_fst.*.fst.summary` (Table ST3)
- `global_ancestry_tables/cohort_global_ancestry.tsv` (mean AMR/EUR/AFR/EAS per cohort, cases, controls; per model)
- `global_ancestry_tables/global_ancestry_tests_gwas8484.tsv` (Kruskal-Wallis, case-control OLS with cohort, Mann-Whitney per cohort, supervised vs unsupervised r)
- `global_ancestry_tables/global_ancestry_gwas8484_individuals.tsv` (per-individual fractions; input of Figure S1 / Table ST2)
- `global_ancestry_tables/pure95_check_gwas8484.tsv` (reference purity per model)

## Notes
- The study panel is read through `cohort.keep`; the ADMIXTURE input has 8,484 study + 811 reference individuals
  (supervised input: 8,484 + 708, no EAS).
- The config key `qc.drop_strand_ambiguous` is not read by the scripts: strand-ambiguous SNPs are kept and checked
  (`ref_amb_check.py`), as described in the Supplemental Methods.
- `global_ancestry_gwas8484.py` was trimmed for publication: the original also compared the result with an earlier run
  and wrote a log-derived methods table; those parts did not compute any reported value and were removed.
- Supplementary Figure S1 and Table ST2 were drawn from the tables above by a plotting script that recomputes nothing;
  it is not included.
