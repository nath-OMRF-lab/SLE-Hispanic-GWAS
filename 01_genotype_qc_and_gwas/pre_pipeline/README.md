# Genotype preparation outside the per-cohort pipeline

One step changed the genotype data before the per-cohort GWAS:

1. `duplicate_check/`: cross-cohort duplicate and monozygotic-twin detection. Its result decides which individuals
   are removed from MEX1 and MEX2 before the per-cohort GWAS (`../pipeline`).

---

## 1. Cross-cohort duplicate check (`duplicate_check/`)

### What it does in the article
Methods, "Genotyping, imputation, and quality control" and Supplemental Methods "Individuals excluded":
duplicate and monozygotic-twin pairs across the Hispanic/Latino cohorts (KING kinship > 0.354; 168 pairs) were
resolved by keeping the individual in the larger cohort, which removed 43 individuals from MEX1 and 125 from MEX2.

### Inputs
The raw (before deduplication) PLINK 1.9 fileset of each cohort (`.bed/.bim/.fam`, GRCh37): LAMR, CLM, MEX (= MEX1),
MEX123 (= MEX2), YUC. `.fam` column 6 = case/control status.

### Software
Python 3.10 with pandas and openpyxl; PLINK 1.9 (v1.90b3w; merge, pruning) and PLINK 2.0 (v2.00a3.3LM; KING).

### How to run
Edit the placeholders in `run_duplicate_check.sbatch` (cohort prefixes, plink paths, SLURM partition), then from
this folder:
```bash
sbatch run_duplicate_check.sbatch
# or directly:
python3 find_duplicates.py --cohort LAMR=path/to/LAMR/raw --cohort CLM=path/to/CLM/raw \
    --cohort MEX=path/to/MEX/raw --cohort MEX123=path/to/MEX123/raw --cohort YUC=path/to/YUC/raw \
    --plink path/to/plink --plink2 path/to/plink2 \
    --work-dir results/work --out-xlsx results/duplication_report.xlsx
```

### Method and key parameters
1. Autosomal positions present in all cohorts with the same allele pair (order ignored); positions with more than
   one record in a cohort dropped.
2. Variants renamed `chr:pos`, cohorts merged (PLINK 1.9 `--bmerge`).
3. LD pruning: `--indep-pairwise 50kb 5 0.2`.
4. KING-robust kinship for all pairs: `plink2 --make-king-table` (listing floor 0.0884).
5. Duplicate / MZ twin: kinship > 0.354 (article value).

### Outputs
`results/duplication_report.xlsx` with sheets `Summary`, `Duplication_Matrix` (cohort x cohort counts),
`Case_Duplicates`, `Control_Duplicates`, `Duplicate_Pairs_Detail` (one row per pair: cohort, FID, IID, status and
kinship of both members). Article run: 168 pairs (43 LAMR x MEX, 4 LAMR x MEX123, 121 MEX x MEX123; none involving
CLM or YUC).

### Applying the result (no script)
From each pair, the member in the smaller cohort was removed (cohort size order LAMR > CLM > MEX > MEX123). The two
removal lists (FID IID; 43 from MEX, 125 from MEX123) were written from `Duplicate_Pairs_Detail` and applied with
```bash
plink2 --bfile path/to/MEX/raw    --remove removed_from_MEX.txt    --make-bed --out path/to/MEX_dedup/raw
plink2 --bfile path/to/MEX123/raw --remove removed_from_MEX123.txt --make-bed --out path/to/MEX123_dedup/raw
```
LAMR, CLM and YUC were not changed. The removal lists are individual-level data and are not included.

### Notes
- The deduplicated MEX and MEX123 files were first built with an earlier, local version of the same method
  (`check_multi_cohort_duplicates.py`), run on the four cohorts without YUC (134 pairs) and then again with YUC added,
  which found 34 more pairs; the larger-cohort rule was applied after each run. `find_duplicates.py` was then run once
  on all five cohorts and reports all 168 pairs, which give exactly the final removal lists. Only this one-pass
  version is included.

The merged five-cohort panel used by the ancestry analyses is built in `../../08_ancestry/panel_build/`.
