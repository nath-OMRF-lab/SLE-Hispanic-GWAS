# 08_ancestry: global ancestry, local ancestry and ancestry-aware association

Code behind the Methods subsections "Global ancestry" and "Local ancestry inference and ancestry-aware association"
(and the matching Supplemental Methods), the local-ancestry Results, Figure 3B/3C, and Supplementary Figures/Tables
S1-S3 (global ancestry, reference PCA, Fst), S4/ST10, ST11, S8 and S9.

| Folder | Step | Feeds |
|---|---|---|
| `panel_build/` | Merged, GRCh37-harmonised genotype panel of the 8,484 individuals (Supplemental Methods, "Merged genotype panel") | input of all three folders below |
| `global_ancestry/` | ADMIXTURE (unsupervised K = 2-5, K = 4 used; supervised K = 3), reference PCA, Hudson Fst | Results (cohort ancestry), Supplementary Figure S1, Tables ST2, ST3, Figure S3 |
| `local_ancestry_inference/` | SHAPEIT5 phasing, RFMix v2 three-way (AMR/EUR/AFR) calls, Tractor haplotype counts and dosages | input of `tractor_association/` |
| `tractor_association/` | Haplotype-count logistic models at the 106 loci, genome scan, Tractor multiway/collapsed scans, per-allele effects, regional ancestry test | Results, Figure 3B/3C, S4/ST10, ST11, S8, S9 |

Order of running: `panel_build` first; then `local_ancestry_inference` and `global_ancestry` (independent); `tractor_association` needs the
outputs of `local_ancestry_inference`.

Shared inputs (not distributed; individual-level data):
- the merged genotype panel of the five Hispanic/Latino cohorts (LAMR, MEX1, MEX2, CLM, YUC): imputed hard calls, SNPs
  present in all five cohorts, GRCh37, PLINK 1 binary (`Hispanic_fullyuc_8484.{bed,bim,fam}`, 8,484 individuals), built by `panel_build/`.
- the keep list and `.fam` (phenotype 2 = case, 1 = control) of the 8,484 individuals of the association analyses.

Public resources: the harmonized Human Genome Diversity Project + 1000 Genomes resource (hg19) cited in the
Supplemental Methods, as per-chromosome VCFs (`HGDP_1kGP.chr{chr}.hg19.vcf.gz`), and the b37 genetic maps distributed
with SHAPEIT5 (`chr{chr}.b37.gmap.gz`).

All jobs were run on a SLURM cluster. Each subfolder README gives the exact commands.

Not included here (see the notes of each subfolder):
- the strand-ambiguous exclusion list applied to the panel before RFMix (reference A/T-C/G check);
- the earlier ADMIXTURE run (K = 4, 889 reference individuals with LAMR, MEX1, MEX2 and CLM) from which the
  >95%-pure reference individuals were selected; only the selection script (`global_ancestry/scripts/build_pure_reference_panel.py`) is here;
- the genome-wide four-way RFMix run and the ancestry-switch counts (Supplementary Table ST4).
