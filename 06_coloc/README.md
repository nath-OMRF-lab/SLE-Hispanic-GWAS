# 06 - Colocalization with cis-eQTLs (per-gene coloc.abf)

## What this step does in the article
Tests, for each non-HLA locus and each eGene, whether the SLE association (METAL-9) and gene expression share a causal
variant, in 15 cis-eQTL datasets: 13 unstimulated immune cell types from DICE, eQTLGen whole blood and GTEx v8 whole
blood. Results feed Methods "Fine-mapping and functional annotation", Supplemental Methods "colocalization", the
COLOC sheets of Supplementary Table ST13, the "COLOC Gene (H4)" column of Supplementary Table ST16 and Table 3, and the
Results sentence "COLOC identified a colocalizing eQTL gene at 67 of the 106 non-HLA loci".

## Inputs
| File | Format |
|---|---|
| Locus table (for `prepare_coloc_inputs.py`) | TSV with header: `code name chr start end` (GRCh37 locus boundaries; Supplementary Table ST5/ST6) |
| METAL-9 meta-analysis | METAL output; columns used by position: 0 chr, 1 pos, 3 effect allele, 4 other allele, 9 beta, 10 SE, 11 P (GRCh37) |
| DICE cis-eQTL VCFs (13 cell types: B_CELL_NAIVE, CD4_NAIVE, CD8_NAIVE, M2 (= non-classical monocytes), MONOCYTES, NK, TFH, TH1, TH17, TH2, THSTAR, TREG_MEM, TREG_NAIVE) | VCF with INFO `Gene`, `GeneSymbol`, `Beta`, `Pvalue`; download from dice-database.org |
| eQTLGen cis-eQTLs | `2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz` and the allele-frequency file `2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz` (eqtlgen.org) |
| GTEx v8 Whole_Blood pairs | lifted to GRCh37 and restricted to P < 0.005; columns `chr pos Ens_gene_id rsnumber pvalue beta ref alt Mean.TPM FDR` |

Formatted eQTL files read by the COLOC script:
- DICE: `chr pos rsID eGeneID eGeneName beta_eQTL pval_eQTL` (no SE)
- eQTLGen, GTEx: `chr pos rsID eGeneID eGeneName beta_eQTL SE_eQTL pval_eQTL FDR_eQTL`

GWAS file (from `prepare_coloc_inputs.py`): `chrom pos ea nea beta se p`. Locus file: `chr start end loci`.

## Software
- R 4.4.1 (MKL build), Bioconductor 3.19, R packages `coloc` 5.2.3, `data.table`, `yaml`
- Python 3 (standard library only) for the preparation and selection scripts
- bcftools for the DICE VCF conversion

## How to run
```bash
# 1. GWAS and locus inputs (106 non-HLA loci, boundaries +/- 500 kb)
python scripts/prepare_coloc_inputs.py loci.tsv metal9.result coloc_loci.txt coloc_gwas_metal9.tsv

# 2. eQTL files
bash scripts/convert_dice_vcfs.sh path/to/dice_vcfs path/to/eqtl          # -> <celltype>_eQTL.tsv
python3 scripts/convert_eqtlgen_v2.py eqtlgen_cis.txt.gz eqtlgen_af.txt.gz path/to/eqtl/eQTLGen_formatted_v2.tsv
Rscript scripts/convert_gtex_whole_blood.R Whole_Blood_GRCh37_pLT0.005.tsv path/to/eqtl/Whole_Blood_formatted.tsv

# 3. One config per eQTL dataset in config/ (config_<DATASET>.yaml, 15 files), then the SLURM array
mkdir -p logs && sbatch run_coloc_array.sbatch
#    or a single dataset:
Rscript scripts/Colocalization_PerGene_Locus.R config/config_B_CELL_NAIVE.yaml results/pergene/B_CELL_NAIVE_pergene_coloc.tsv

# 4. COLOC gene per locus
python scripts/select_coloc_gene.py results/pergene coloc_gene_per_locus.tsv
```
Configs: copy `config/config_B_CELL_NAIVE.example.yaml` for each of the 13 DICE cell types (change `OutDir` and
`eQTLFile`), and `config/config_eQTLGen.example.yaml` for eQTLGen and GTEx whole blood (SE in column 7, P in column 8).
No config generator was used for the article; the 15 configs differ only in these fields. `run_coloc_array.sbatch`
takes every `config/config_*.yaml` that is not an `.example.yaml`, so it expects exactly 15.

## Key parameters (article values)
| Parameter | Value | Where |
|---|---|---|
| GWAS | METAL-9 (9-cohort fixed-effects meta-analysis), GRCh37 | config `GWASFile` |
| Loci | 106 non-HLA loci; HLA locus (Loc-46) not tested | `prepare_coloc_inputs.py` |
| Window | locus boundaries +/- 500 kb (start truncated at 0 for two loci) | `prepare_coloc_inputs.py` |
| MHC filter | chr6 28,477,897-33,448,354 removed | `Colocalization_PerGene_Locus.R` |
| Matching | chr + GRCh37 position; one row per position (lowest P) in each dataset and gene | `Colocalization_PerGene_Locus.R` |
| Trait type | `quant`, sdY = 1, for both datasets | `Colocalization_PerGene_Locus.R` |
| SE when missing (DICE) | abs(beta / qnorm(P/2)) | `Colocalization_PerGene_Locus.R` |
| Priors | p1 = p2 = 1e-4 (coloc defaults), p12 = 1e-5 | `Colocalization_PerGene_Locus.R` |
| eQTLGen beta, SE | beta = Z/sqrt(2f(1-f)(N+Z^2)), SE = 1/sqrt(2f(1-f)(N+Z^2)) | `convert_eqtlgen_v2.py` |
| eQTLGen, GTEx pairs | P < 0.005 | `convert_eqtlgen_v2.py`; GTEx pre-filtered |
| Colocalization call | H4 > 0.75, >= 10 overlapping variants, overlap contains a variant with GWAS P <= 1e-6 | `select_coloc_gene.py` |
| COLOC gene | gene colocalizing in the most datasets; ties: highest H4 | `select_coloc_gene.py` |

## Outputs
- `results/pergene/<DATASET>_pergene_coloc.tsv`: one row per locus x eGene: `loci region eGeneID eGeneName nsnps
  minP_GWAS_overlap minP_eQTL_overlap H0 H1 H2 H3 H4 top_snp top_SNP.PP.H4 top_pGWAS top_peQTL`
- `coloc_gene_per_locus.tsv`: `locus coloc_gene max_H4 n_eqtl_datasets datasets other_colocalizing_genes`

## Notes and caveats
- The 13 immune cell-type datasets are the DICE cis-eQTL files (Schmiedel et al. 2018), as stated in the
  Supplemental Methods. Some file and config names in the original run used a "4pop" prefix; it does not refer to
  ImmuNexUT.
- An earlier locus-level COLOC script, which pooled all eGenes of a locus into one coloc.abf call, was superseded
  by the per-gene script and is not included.
- `convert_gtex_whole_blood.R` also derives the GTEx SE from beta and P (abs(beta)/abs(qnorm(P/2))), as the input
  file has no SE. Where the GTEx file has no gene symbol it fills names from the other formatted eQTL files in the
  output folder, so run it after the DICE and eQTLGen conversions.
- The GTEx liftover to GRCh37 and the P < 0.005 pre-filter were done before `convert_gtex_whole_blood.R`; the script
  for that step was not located.
- `select_coloc_gene.py` contains the selection lines of the gene-prioritization table builder used for the article
  (the rest of that builder, which also assembled other columns, is not part of this step).
- `prepare_coloc_inputs.py` reads locus boundaries from a plain TSV; the article run read them from the locus
  workbook and then replaced the two merged loci (chr16 Loc-91, chr17 Loc-98) with their merged boundaries. The
  window rule is the same.
- The eQTL data and GWAS summary statistics are not distributed here.
