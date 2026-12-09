# 05 Fine-mapping (SuSiEx)

## What this step does in the article

Fine-maps each non-HLA locus jointly across three ancestries with SuSiEx (Methods, "Fine-mapping and functional annotation"; Supplemental Methods, "statistical fine-mapping"). Its credible sets and PIPs are the basis of the fine-mapping Results, the supplementary fine-mapping figure and table ST7, and the top-PIP SNPs used in later tables. The pipeline is susiexSNAKmake (commit `2c8e9d2`), reduced to its SuSiEx path. The article reports no SuSiE-R results, so the SuSiE-R rules were removed.

## Contents

| Path | Role |
|---|---|
| `Snakefile` | Entry point: reads the region file, widens regions < 50 kb, `rule all`. |
| `rules/01_extract.smk` | `extract_sumstats`, `extract_refpanel` (per population and locus). |
| `rules/02_run_susiex.smk` | `run_susiex` (per locus, all three populations in one SuSiEx call). |
| `rules/04_export_summary.smk` | `export_summary_table`: one workbook over all loci. |
| `scripts/` | `extract_locus_sumstats.py`, `extract_refpanel_locus.py`, `run_susiex.py`, `export_summary_table.py`, `gene_annotation.py`. |
| `config/analysis.example.yml` | Populations, N, LD panels, SuSiEx options (article values). |
| `config/loci.example.txt` | Region-file format (three example rows). |
| `submit.sh` | Slurm submission through Snakemake `--cluster`. |
| `prepare_eur_input/` | The two steps that turned the European METAL output into the `eur.tsv` used here (strand fix at palindromic SNPs, dbSNP rsIDs). |

## Inputs

- Region file (`loci`): tab-separated, header `loci chr start end`, GRCh37 bp. The article used the 106 non-HLA locus bounds (ST5), with Loc-91 set to its lead SNP rs9938606 +/- 500 kb (16:49,129,206-50,129,206). The run's region file uses the legacy names (LOC_x / Novel_x). ST5 maps them to Loc-1..Loc-110.
- GWAS files, one per population. `scripts/extract_locus_sumstats.py` has a fixed reader for each:
  - `hisp`: His-METAL (five Hispanic/Latino cohorts; METAL output). Columns `Chromosome`, `Position`, `MarkerName` (rsID), `Allele1`, `Allele2`, `Effect`, `StdErr`, `P-value`.
  - `eur`: fixed-effects METAL meta-analysis of Bentham, Julia and Sakaue (European). Columns `chrom`, `pos`, `ea`, `nea`, `beta`, `se`, `p`, `varid` (`chr:pos:nea:ea`), `rsid` (dbSNP 151; see `prepare_eur_input/`).
  - `eas`: Wang et al. 2021 (East Asian). Columns `snpid` (rsID), `chrom`, `pos`, `ea`, `nea`, `beta`, `se`, `p`.
- LD reference panels: 1000 Genomes Phase 3 in PLINK 1 binary format, rsID-based, GRCh37: AMR (347), EUR (503), EAS (504). Example source: the MAGMA 1000 Genomes reference files (https://ctg.cncr.nl/software/magma). Summary statistics are matched to the panels by rsID.
- Gene table (`gene_annotation`): tab-separated `chr, start, end, feature_type, gene_name, gene_type, strand` (flattened GENCODE GTF, GRCh37). It only gives the nearest-gene column of the workbook. Not included (108 MB).

## Software

- SuSiEx (https://github.com/getian107/SuSiEx, built from source with `make`), with the `plink` binary in `SuSiEx/utilities/`. The SuSiEx commit used was not recorded.
- PLINK 2 (`plink2/2.00a3.3LM`) for slicing the panels.
- Python 3.10.2 with pandas and openpyxl.
- Snakemake: `submit.sh` uses `--cluster`, which needs Snakemake 7 or earlier. The DAG was checked with Snakemake 9.23 (`snakemake -n`). With Snakemake 8 or later, run through an executor plugin or profile instead of `submit.sh`.
- `prepare_eur_input/`: Python 3 with pandas, numpy and scipy.

## How to run

1. Copy `config/analysis.example.yml`, fill in the paths, and write the region file.
2. Dry run, then run:
```
snakemake -n --snakefile Snakefile --configfile config/analysis.example.yml
bash submit.sh --jobs 10            # Slurm, Snakemake 7
# or locally: snakemake --cores 8 --snakefile Snakefile --configfile config/analysis.example.yml
```
Making the European input (run once, before the pipeline):
```
python prepare_eur_input/build_susiex_eur_v2.py path/to/mrmegask/results path/to/eur.tsv --apply
python prepare_eur_input/annotate_eur_rsid.py path/to/eur.tsv path/to/dbSNP151_GRCh37_vcf_dir --apply
```

## Key parameters (article values)

| Parameter | Value |
|---|---|
| `--n_sig` | 10 |
| `--mult-step` | true |
| `--level` | 0.95 |
| `--min_purity` | 0.5 (SuSiEx default; not passed) |
| `--pval_thresh` | 1e-5 |
| `--maf` | 0.005 |
| `--keep-ambig` | false |
| `--max_iter` | 100 (SuSiEx default; not passed) |
| `--tol` | 1e-4 (SuSiEx default; not passed) |
| N (`--n_gwas`) | His-METAL 8,484; European 496,337 (10,995 + 2,431 + 482,911); East Asian 12,653 |
| LD panels | 1000 Genomes Phase 3 AMR / EUR / EAS |
| Minimum region width | 50 kb (narrower regions widened symmetrically; `MIN_LOCUS_WIDTH` in the Snakefile) |
| Loc-91 window | lead rs9938606 +/- 500 kb |
| HLA region | not fine-mapped (not in the region file) |

The defaults of `--min_purity`, `--max_iter` and `--tol` were confirmed in the SuSiEx log of the article run.

## Outputs

- `results/<locus>/susiex/susiex.cs`, `susiex.snp`, `susiex.summary`: raw SuSiEx output (credible-set members and PIPs, per-SNP PIPs, per-set purity and per-ancestry posterior probabilities).
- `results/<locus>/susiex/susiex_credible_set.tsv`: SNP, CHR, BP, CS, PIP.
- `results/summary/susiex_summary.xlsx`: sheets Overview (one row per locus), Credible_Sets, Credible_Set_SNPs.

## Notes

- **ST7 summaries are computed outside this pipeline.** The per-variant overall PIP (1 - prod(1 - PIP_c) over credible sets), the "active in an ancestry" call (posterior >= 0.8), the top-SNP tie rule and the "confidently fine-mapped" flag (top PIP >= 0.5) are applied to these outputs when ST7 and the article tables are built. That code is not in this folder.
- **European input.** The article describes `eur.tsv` as a fixed-effects METAL meta-analysis of Bentham, Julia and Sakaue (variants in at least two of the three; N = their sum), made by the meta-analysis pipeline (`03_meta_analysis`, most likely target `EUR_min2`). The run folder of that METAL job no longer exists, so the exact command could not be confirmed. Two patches were then applied to the file:
  1. `build_susiex_eur_v2.py` corrected the strand of palindromic (A/T, C/G) SNPs. It recomputes only the affected rows from the harmonized per-cohort files of the meta-analysis pipeline and leaves all other rows unchanged.
  2. `annotate_eur_rsid.py` added dbSNP 151 rsIDs, so that SuSiEx can match the European SNPs to the rsID-based 1000 Genomes panel. Without them, no European SNP matched and SuSiEx silently dropped the European data.

  The article results were made with the patched file. In both scripts the original hard-coded input and output paths are now command-line arguments; nothing else changed.
- The original region file also held four regions that were later dropped from the locus list (no SNP at P < 5e-8). Their results were not used.
- The rule shell blocks load the cluster's environment modules (`module load ...`). Where modules do not exist, the line is skipped (`|| true`), and the tools must be on `PATH`.
- Rules removed from the original pipeline because they are not used in the article: regional plots and locus index (`03`, `05`), SuSiE-R (`06`-`08`), FINEMAP (`09`-`11`), evidence overlays (`12`-`14`), and the in-sample / out-of-sample LD runs (`15`, `16`).
