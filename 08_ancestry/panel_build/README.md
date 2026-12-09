# Merged five-cohort genotype panel (`panel_build/`)

## What it does in the article
Supplemental Methods, "Merged genotype panel": one panel of the 8,484 individuals of the association analyses with
the imputed best-guess genotypes of all five cohorts, aligned to the GRCh37 reference genome; 7,038,628 SNVs. Used
for global ancestry (ADMIXTURE) and local ancestry (RFMix, Tractor), i.e. Figure 3 and the local-ancestry
supplementary figures and tables.

## Inputs (placeholders at the top of `build_panel.sbatch`)
- Per-cohort GWAS inputs (PLINK 1.9, GRCh37): LAMR, CLM, MEX1 and MEX2 (deduplicated; see `../../01_genotype_qc_and_gwas/pre_pipeline/`).
- YUC TOPMed-imputed dosages (PLINK 2 pfile, GRCh38) and the YUC GWAS `.fam` (sex, phenotype).
- Keep file of the 8,484 individuals (FID IID; YUC rows have FID `YUC`).
- GRCh37 reference FASTA (Ensembl contig names 1..22, with `.fai`), UCSC `hg38ToHg19.over.chain.gz`.
- Lead SNVs to force-include: tab-separated, no header, `chr pos alleleA alleleB` (GRCh37; the 109 non-HLA
  lead SNVs and the 25 local-ancestry targets, with their His-METAL alleles).

## Software
bash; PLINK 1.9 (v1.90b3w) and PLINK 2.0 (v2.00a3.3LM); Python 3.10 with numpy, pandas, pyfaidx, pyliftover.

## How to run
Set the paths (absolute) in `build_panel.sbatch`, then `bash build_panel.sbatch` (or `sbatch`, with `S` set to
this folder). Steps leave `.done` flags and are skipped on rerun.

## Rules, in order (article values)
1. Individuals of the keep file; autosomes; biallelic A/C/G/T SNVs (`plink2 --autosome --snps-only just-acgt
   --max-alleles 2`); records with duplicated `chr:pos:alleles` removed (`--rm-dup exclude-all`).
2. YUC only: dosages to best-guess calls (`--hard-call-threshold 0.4999999`), then GRCh38 -> GRCh37 with pyliftover
   (`liftover_yuc.py`; kept when mapped to one position on the same chromosome, + strand); `.fam` rows replaced by the
   YUC GWAS `.fam` (`fix_yuc_fam.py`).
3. Harmonisation to the GRCh37 FASTA (`harmonize_to_fasta.py`): multi-record positions dropped (except the forced lead
   record); non-ambiguous SNVs kept when the reference base equals an allele or its complement (strand flip);
   A/T and C/G SNVs kept only when the reference base equals an allele, never flipped; REF = PLINK A2, ID =
   `chr:pos:REF:ALT`.
4. SNVs with the same ID in all five cohorts; plus cohort-specific coverage gaps (> 1 Mb without SNVs in one cohort
   where the other four share >= 1,000 SNVs/Mb) filled with the other four cohorts' SNVs (`gap_fill.py`).
5. Per-cohort missingness < 0.02.
6. A/T and C/G allele-frequency check (`amb_af_filter.py`): dropped when pooled MAF is 0.40-0.50, when a cohort's
   frequency differs from the other four by more than that cohort's 99.9th percentile over non-ambiguous SNVs, or
   when the flipped frequency fits better.
7. Lead SNVs kept regardless of steps 4-6 and 8.
8. Merge (PLINK 1.9), MAF >= 0.01 in the 8,484 individuals.

## Outputs
`<OUT>/Hispanic_fullyuc_8484.{bed,bim,fam}` (GRCh37, REF = A2, ID `chr:pos:REF:ALT`), `lead_snv_ids.txt`,
`sample_cohort.tsv` (FID, IID, cohort), and per-step logs and counts in `<OUT>/work/`.

## Notes
- Left out: the per-chromosome VCF export, the verification scripts and the RFMix-input preparation (reference
  A/T-C/G check); they convert or check the panel, or belong to the local-ancestry step.


Run after the meta-analysis and locus definition: the lead SNVs of the article's loci are force-included.
