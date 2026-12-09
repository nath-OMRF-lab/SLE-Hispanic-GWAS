# Local ancestry inference (SHAPEIT5 + RFMix v2 + Tractor extract_tracts)

## What it does in the article
Phases the merged genotypes of the five Hispanic/Latino cohorts with SHAPEIT5, infers three-way (AMR / EUR / AFR)
local ancestry with RFMix v2 against the >95%-pure HGDP + 1000 Genomes reference panel (106 AMR, 279 EUR, 323 AFR),
and converts each phased haplotype into ancestry-specific haplotype counts and allele dosages with Tractor
`extract_tracts`. Methods "Local ancestry inference and ancestry-aware association" and Supplemental Methods
"Phasing and RFMix". All analyses in `../tractor_association/` read these outputs.

## Inputs
- Genotypes: the merged five-cohort panel (PLINK 1 binary, GRCh37, 8,484 individuals) minus strand-ambiguous SNVs that
  failed the reference check, made with `prep_rfmix_input.sh` (needs the panel, `rfmix_ref_ambiguous_exclude.txt` and
  `lead_snv_ids.txt`, one variant ID per line, from the panel build). Phenotype in the `.fam` (2 = case, 1 = control).
- Reference: HGDP + 1kGP harmonized VCFs, hg19, `resources/hgdp_1kgp_reference_wholegenome/release_hg19/HGDP_1kGP.chr{chr}.hg19.vcf.gz`,
  and the >95%-pure panel list `resources/hgdp_1kgp_reference_wholegenome/panel/combined.pure95.panel.tsv`
  (two columns `sample population`; made by `../global_ancestry/scripts/build_pure_reference_panel.py`).
- Genetic maps: `resources/geneticmaps37/chr{chr}.b37.gmap.gz` (SHAPEIT5 b37 maps).
- Regions: `loci/*.txt` (columns `locus chr start end`, GRCh37), one file per RFMix run (below).

Paths in `configs/analysis.yml` may be absolute or relative to the work directory.

## Software
- SHAPEIT5 v5.1.1 (`phase_common`), RFMix v2.03-r0, Tractor `extract_tracts.py` (included, from the Tractor repository,
  Atkinson et al. 2021)
- bcftools 1.9, PLINK 2.00a3.3lm (region extraction), PLINK 1.90b3w (`prep_rfmix_input.sh`)
- Python 3.10 with pandas, numpy, pyyaml; Snakemake (run through `submit.sh` on SLURM)
- Module names are in `configs/software.yml` (copy of `configs/software.example.yml`).

## How to run
Make one work directory per RFMix run, each holding a copy of `rules/ scripts/ utils/ submit.sh run_stages.sh` and its
own `configs/analysis.yml` + `configs/software.yml` (`utils/bioconfigme.py` always reads `<work dir>/configs/analysis.yml`).
The four article runs use the same `analysis.yml`, changing only `results_dir`, `tractor.output_dir` and `data.loci_file`:

| Run (results_dir) | data.loci_file | Content |
|---|---|---|
| `windows` | `loci/loci_windows_fullyuc.txt` | +/-10 Mb windows around 13 lead SNPs / TSSs on chromosomes 1, 3, 5, 6, 7, 10, 11, 12, 15, 16, 17 (chr16 window 36.96-59.63 Mb) |
| `wc6` | `loci/loci_chr6_nohla_fullyuc.txt` | whole chromosome 6 without the HLA region (25-34 Mb) |
| `wc1116` | `loci/loci_wholechr_11_16_fullyuc.txt` | whole chromosomes 11 and 16 |
| `rest110` | `loci/loci_rest110_fullyuc.txt` | +/-10 Mb windows, merged per chromosome, around the remaining loci |

The four `results_dir` should be subfolders of one results root (`.../results_hisp_fullyuc_localanc/{windows,wc6,wc1116,rest110}`),
which is `LA_RESULTS_DIR` in `../tractor_association/`.

```bash
# 0. RFMix input panel (once)
bash prep_rfmix_input.sh path/to/panel_fullyuc_8484 path/to/results_hisp_fullyuc_localanc/panel_input
# 1-7. in each work directory: all stages, 36 parallel jobs; SHAPEIT5/RFMix of chr6 need a high-memory node
cd wd_windows && sbatch --wrap "bash run_stages.sh 1 7 36 5"   # e.g. high-memory from stage 5 (phasing)
```
`run_stages.sh <first> <last> <jobs> [highmem_from_stage] [--dry-run]` runs, in order, `build_reference_sample_lists`,
`subset_reference_panel_done`, `prepare_cohort_regions_from_plink_done`, `harmonize_cohort_alleles_done`,
`phase_cohort_for_rfmix_done`, `run_rfmix_done`, `extract_tracts_done`, each through `submit.sh` (Snakemake + sbatch).
Set `HIGHMEM_PARTITION` and `DEFAULT_PARTITION` to your cluster's partition names.

## Key parameters (article values)
| Parameter | Value | Where |
|---|---|---|
| Reference populations | HGDP Colombian, Karitiana, Maya, Pima, Surui, 1kGP PEL (AMR); CEU, TSI (EUR); YRI, ESN (AFR) | `configs/analysis.yml` `reference`, `ancestry` |
| Reference purity | > 95% own continental ancestry (106 AMR, 279 EUR, 323 AFR) | `combined.pure95.panel.tsv` |
| Ancestry codes | AMR 0, EUR 1, AFR 2 | `step5.sample_map_label_codes` |
| Phasing | SHAPEIT5 5.1.1 `phase_common` with the reference haplotypes and b37 maps | `scripts/phase_cohort_chr.sh` |
| RFMix | v2.03-r0, only `-f -r -m -g -o --chromosome` given (default model settings) | `scripts/run_rfmix_chr.sh` |
| Windows | +/-10 Mb around each lead SNP, overlapping windows merged; four runs | `loci/*.txt` |
| HLA | chromosome 6, 25-34 Mb excluded in the whole-chromosome run | `loci/loci_chr6_nohla_fullyuc.txt` |
| Tractor | `extract_tracts.py --num-ancs 3` on the phased VCF and RFMix `.msp.tsv` | `rules/extract_tracts.smk` |

## Outputs (per run, under `results_dir`)
- `cohort_phasing/chr{chr}.phased.vcf.gz` (phased study genotypes)
- `rfmix/chr{chr}.deconvoluted.{msp.tsv,fb.tsv,rfmix.Q}` (RFMix calls; `fb.tsv` = forward-backward posteriors)
- `tractor/chr{chr}.phased.anc{0,1,2}.{hapcount,dosage}.txt` (per-SNP, per-individual AMR/EUR/AFR haplotype counts and
  allele dosages; columns `CHROM POS ID REF ALT` then one per individual)

## Notes
- Same code as the original pipeline; only the stages used by the article are kept. Steps the original runs also
  executed but whose outputs no article analysis reads (merged RFMix Q/msp tables, posterior diagnostic, confidence
  mask, plots) are left out.
- In the `windows` run, `extract_tracts` was run in chunks split at RFMix window starts with the same
  `extract_tracts.py`, and the chunk outputs concatenated; the output is the same as the single-pass rule here
  (checked byte for byte on one chromosome). The `wc6` run used `bcftools/1.3.1` on the high-memory nodes. Resource
  requests (memory, cores) also differed between runs. None of these change the results.
- `phase_cohort_for_rfmix.smk` and `run_rfmix.smk` request 128 GB; chromosome 6 needed a high-memory node
  (`--prefer-highmem`).
- The rules compare path patterns built with `os.path.join`, so they must run on Linux (on Windows the pattern checks fail).
- The whole-chromosome runs of chromosomes 6, 11 and 16 were originally done in separate copies of the pipeline
  (`ancestorymap_tractor_wholechr3`, `ancestorymap_tractor_chr6fix`); the article values come from the `wc6` / `wc1116`
  reruns made with this code, so those copies are not included.
