# Local-ancestry association (haplotype-count models and Tractor)

## What it does in the article
Tests whether the inferred ancestry of the segment at each SLE locus is associated with SLE, using the Tractor
haplotype counts and dosages from `../local_ancestry_inference/`:
- the joint logistic model SLE ~ H_AMR + H_EUR + PC1-PC10 at the lead SNP (or nearest marker) of the 106 non-HLA loci,
  AMR vs EUR OR = exp(b_AMR - b_EUR), Wald test with the full covariance, Bonferroni 0.05/106 (Results, Figure 3,
  Supplementary Figure S4 / Table ST10); risk-allele frequency His-METAL vs European and its correlation with the
  OR (Results, Figure 3C);
- the same model every 10 kb across the inferred regions (genome scan, Figure 3B; MHC peak);
- Tractor multiway (AFR reference) and collapsed (AMR vs non-AMR, EUR vs non-EUR) scans within +/-500 kb of the
  Hispanic-dominated loci, linear regression in Hail with 10 PCs (Supplementary Tables ST10, ST11; genomic inflation);
- per-allele AMR vs EUR effects at the lead SNPs (logistic Tractor model, Wald test; Supplementary Figure S9);
- regional ancestry: case status on the mean AMR dosage over the locus window, 10,000 permutations, and the
  PC + cohort-adjusted version (Supplementary Figure / Table S8).

## Inputs
`LA_RESULTS_DIR` = the results root of the local-ancestry runs, laid out as
`windows/ wc6/ wc1116/ rest110/` (each with `tractor/` and `rfmix/` from `../local_ancestry_inference`). The scripts
add `pca/`, `tractor_gwas_multiway/`, `tractor_gwas_collapsed/`, `leadsnp_extract/`, `la_scan/` and
`windows/tractor_collapsed/`, `windows/rfmix_regions/` under it.

Other inputs (not distributed):
- `PHENO_FAM`: PLINK `.fam` of the 8,484 individuals (phenotype 2 = case, 1 = control); `KEEP`: their FID IID.
- The RFMix input panel (PLINK 1 prefix) for the PCs; the panel's `sample_cohort.tsv` (FID IID cohort) for the
  cohort-adjusted S8 test.
- `LOCUS_MASTER`: the 107-locus table (tab-separated; columns `code`, `chr`, `lead_snp_pos`, `known_novel`).
- `HIS_METAL`: His-METAL meta-analysis result (METAL format: `MarkerName Chromosome Position Allele1 Allele2 Freq1 Effect ... P-value`).
- `EUR_SUMSTATS` (Sakaue, harmonized: `CHROM POS REF ALT AF`) and `EAS_SUMSTATS` (Wang, harmonized: `chrom pos ea nea eaf`).
- The published Supplementary Table ST10 workbook (`st10_collapsed_regen.py` reads its locus/metric rows).

Included small tables (`config/`):
- `la107_targets.tsv`: the 107 loci with lead SNP, GRCh37 position and the RFMix run that covers it (`source`:
  windows, wc1116, wc6, rest110; `excluded_MHC` for the HLA locus Loc-46). The lead SNP is the variant with the lowest P
  in His-METAL, METAL-9 or MR-MEGA-9.
- `la_tasks.txt`: the 31 (run, chromosome) pairs of those loci (array tasks).
- `regions_s8.tsv`: locus windows of the regional-ancestry test (PCGF5 chr10, and the three chr16 windows).

## Software
- Python 3.10.2 with numpy, pandas, scipy, statsmodels, openpyxl
- Hail 0.2.137 (+ Java 11) for the Tractor scans (`install_hail_local.sh` installs Hail into the user site on first use)
- PLINK 1.90b3w (PCs); SLURM

## How to run
```bash
export LA_RESULTS_DIR=path/to/results_hisp_fullyuc_localanc CODE_DIR=path/to/08_ancestry/tractor_association
export PHENO_FAM=path/to/Hispanic_gwas8484.fam KEEP=path/to/hisp_gwas_8484_lf.keep
S=$CODE_DIR/scripts; mkdir -p logs
# 1. PCs of the local-ancestry models
sbatch $S/pca.sbatch path/to/panel_input/Hispanic_fullyuc_8484_rfmix
# 2. collapsed two-group tables (chr10, 11, 16 of the windows run)
python3 $S/collapse_groups.py $LA_RESULTS_DIR/windows/tractor $LA_RESULTS_DIR/windows/tractor_collapsed 10 11 16
# 3. Tractor multiway and collapsed scans (also writes the phenotype/PC tables read by steps 5-7)
sbatch $S/tractor_scans.sbatch
python3 $S/lambda_scans.py lambda.tsv                                      # genomic inflation
python3 $S/st10_collapsed_regen.py Supplementary_Table_ST10.xlsx $LOCUS_MASTER out/   # ST10 collapsed sheets
HIS_METAL=path/to/His-METAL.result python3 $S/select_gwas_la_snps.py out/st11      # ST11 candidate SNPs
# 4. haplotype counts at the lead SNPs (+/-25 kb), then the 106-locus models
sbatch --array=0-30 $S/extract_la110.sbatch
LOCUS_MASTER=path/to/locus_master.tsv python3 -X utf8 $S/la_110loci.py LA
HIS_METAL=... EUR_SUMSTATS=... EAS_SUMSTATS=... python3 -X utf8 $S/la110_viz_data.py LA
# 5. genome scan (Figure 3B)
sbatch --array=0-30 $S/la_scan.sbatch
python3 $S/merge_la_scan.py $LA_RESULTS_DIR/la_scan LA
python3 -X utf8 $S/res10_localancestry_108loci.py LA LA/summary            # counts, regions, frequency r, scan summary
# 6. lead-SNP and region extracts; per-allele effects; regional ancestry test
sbatch --array=0-3 $S/extracts.sbatch
python3 $S/tractor_logistic_wald.py out
python3 $S/build_s8_permutation.py $PHENO_FAM out/s8_permutation.tsv
python3 $S/s8_covariate_adjusted.py $LA_RESULTS_DIR path/to/panel_fullyuc_8484 $PHENO_FAM out/s8_covariate_adjusted.tsv
```

## Key parameters (article values)
| Parameter | Value | Where |
|---|---|---|
| Individuals | 8,484 (2,968 cases) | `PHENO_FAM`, asserted in the scripts |
| PCs | PLINK 1.9 `--maf 0.01 --indep-pairwise 200 50 0.2 --pca 10`; 10 PCs in every model | `pca.sbatch` |
| Locus model | logistic SLE ~ H_AMR + H_EUR + PC1-10 (AFR reference); OR = exp(b_AMR - b_EUR), Wald with covariance | `la_110loci.py` |
| Marker | lead SNP, else nearest Tractor marker within 25 kb (23 loci, at most 4,061 bp) | `la_110loci.py`, `extract_la110.sbatch` |
| Bonferroni | 0.05 / 106 = 4.7e-4; P < 0.05 = suggestive | `la_110loci.py` |
| Tested loci | 106 of 107 (Loc-46, HLA, not tested; Loc-45 from the window of Loc-47) | `config/la107_targets.tsv` |
| Genome scan | first marker per 10-kb bin; a bin in two runs kept once (windows > wc1116 > wc6 > rest110) | `la_scan.py`, `merge_la_scan.py` |
| Tractor scans | multiway (AMR, EUR, AFR; AFR reference; `--min-hap-count 10`) and collapsed AMR/Non_AMR, EUR/Non_EUR; Hail `linreg`, 10 PCs | `tractor_scans.sbatch` |
| Scan window | +/-500 kb of the lead SNP; best = lowest P with no degenerate term (abs(beta) >= 10) | `st10_collapsed_regen.py` |
| ST11 rule | His-METAL P < 5e-3 and collapsed local-ancestry P < 0.05, within 500 kb | `select_gwas_la_snps.py` |
| Per-allele model | logistic SLE ~ H_AMR + H_EUR + dosage_AMR + dosage_EUR + dosage_AFR + PC1-10; Wald b_AMR = b_EUR | `tractor_logistic_wald.py` |
| Regional ancestry | mean AMR dosage over the window (RFMix forward-backward), logistic, 10,000 label permutations, seed 42 | `build_s8_permutation.py` |
| Adjusted regional test | + PC1-10 + cohort; 10,000 within-cohort permutations of residualized dosage, seed 42 | `s8_covariate_adjusted.py` |
| Genomic inflation | median chi2(1) / 0.4549 over the multiway scans (article: 1.46 AMR haplotype count, 1.21 AMR dosage) | `lambda_scans.py` |

## Outputs
- `LA/local_ancestry_110loci.tsv` / `.xlsx`: per locus, marker used, per-ancestry ORs, AMR vs EUR OR, 95% CI, Wald P, class (AMR-risk, EUR-risk, suggestive, no difference, not tested) - Figure 3, S4/ST10
- `LA/la110_data.js`: risk allele and its frequency in His-METAL and in Europeans per locus - Figure 3C
- `LA/la_scan_all.tsv`: genome scan, one marker per 10-kb bin - Figure 3B
- `LA/summary/res10_la108_{significant,regions,summary,frequency,scan}.tsv`: numbers quoted in the Results
- `$LA_RESULTS_DIR/tractor_gwas_multiway/*.multiway.gwas.tsv`, `tractor_gwas_collapsed/chr*.model_*.gwas.tsv`: Tractor scans
- `out/collapsed_besthit_c12fix.tsv` (ST10 collapsed), `out/st11/gwasla_{all_candidates,top_snps}.tsv` (ST11), `lambda.tsv`
- `out/tractor_logistic_wald.tsv` (S9), `out/s8_permutation.tsv` and `out/s8_covariate_adjusted.tsv` (S8)

## Notes
- The Hail scans are linear regressions of case status; their exponentiated coefficients are not odds ratios (as stated
  in the Supplemental Methods).
- Some scripts were written before the final locus renumbering and carry the gene labels of that time:
  MEN1 = Loc-71 (MAP4K2), LINC00502 = Loc-67 (PCGF5); GPT2, N4BP1 and ZNF423 lie in the merged chromosome 16 locus
  Loc-91 (ZNF423). `s8_covariate_adjusted.py` keeps the four windows of the run behind the article values because the
  random generator is shared across loci (the order changes the permutation P values).
- Changes from the original scripts are limited to paths (now environment variables / arguments), removal of
  checks against earlier runs and of "superseded" guards, and removal of plotting/Excel formatting
  (`build_s8_permutation.py` is the computation of the original figure builder; `merge_la_scan.py` is the data-merging
  part of the Figure 3B plotting script). The lead positions in `select_gwas_la_snps.py` are written in directly
  instead of being substituted by a wrapper.
- `extracts.sbatch` keeps only the extracts used here (lead-SNP rows and RFMix posterior windows).
- Plotting scripts (Figure 3, S4, S8, S9 panels, Manhattan plots) and the interactive HTML explorer are not included.
