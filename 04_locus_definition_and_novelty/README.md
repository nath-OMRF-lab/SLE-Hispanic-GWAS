# 04 Locus definition and novelty check

## What this step does in the article

Defines the genome-wide significant loci from the meta-analysis summary statistics by PLINK LD clumping and interval merging (Methods, "Meta-analysis" paragraph on locus definition; locus list in ST5), and checks whether the novel loci had been reported before (Methods, novelty definition). The locus codes, bounds and lead SNPs feed every later step (fine-mapping in `05_fine_mapping`, functional annotation, Tables and Figures).

## Contents

| Path | Role |
|---|---|
| `define_loci.py` | Main locus-definition code (in-house, standalone). Clumping, 250 kb merge, 200 kb padding, and the split check. |
| `lynxgwas_reference/LociIdentifier.java`, `LociProgress.java` | The locus-identification class of LYNXgwas (commit `836b4cc`, https://github.com/AlsammanAlsamman/LYNXgwas) that made the original locus calls. Reference only. |
| `novelty_check/prior_reports.py` | Looks up earlier reports near each novel locus (GWAS Catalog, Khunsriraksakul et al. 2023) and their LD with our lead. |
| `novelty_check/ld/ld_partners.py` | PLINK 1.9 `--r2` between each locus lead and every panel SNV within 1 Mb (r2 >= 0.6). |
| `novelty_check/ld/ld_partners_table.py` | Turns the PLINK `.ld` file into the lead-partner table read by `prior_reports.py`. |
| `novelty_check/ld/pair_ld.py` | PLINK 1.9 `--ld` for single SNP pairs that `prior_reports.py` still needs (r2 < 0.6 or outside the table). |

`define_loci.py` is the main code. It is a standalone port of the LYNXgwas locus-identification step, written so the Methods do not depend on the LYNXgwas application. Run on His-METAL with the Hispanic/Latino LD panel, it reproduced all 29 LYNXgwas His-METAL locus calls exactly (same bounds and top SNP; `[compare] 29 of 29 previous loci reproduced exactly`). The LYNXgwas Java class is kept only so the original calls can be traced. It has no `main` method. In LYNXgwas it is called from the application's server (`LociIdentifier.identify(...)` followed by `writeLociFiles(...)`), and the rest of LYNXgwas is not included here.

## Inputs

Locus definition (`define_loci.py define`):
- Meta-analysis summary statistics, tab-separated with a header. Required columns: chromosome, position (GRCh37), P value and (optionally) a marker ID. The defaults match METAL output: `Chromosome`, `Position`, `P-value`, `MarkerName`. Set other names with `--chr/--pos/--p/--id`.
- LD reference panel in PLINK 1 binary format (`.bed/.bim/.fam`), GRCh37. Variants are matched to the panel by chromosome and position. The article used the Hispanic/Latino genotype panel (8,519 individuals) for the five-cohort analyses and 1000 Genomes Phase 3 (duplicate variant IDs removed) for the nine-cohort analyses.
- Optional `--compare previous_loci.tsv`: an earlier locus table with columns `meta_chr`, `meta_start`, `meta_end`, `top_snp` (the LYNXgwas `loci_detail.tsv` format).

Novelty check:
- `<catalog dir>`: GWAS Catalog association pages, `a_0.json`, `a_1.json`, ... from the REST API v2 (all associations with systemic lupus erythematosus, MONDO_0007915). `prior_reports.py` reads these pages and does not download them. The original download script was not found, so download them yourself, for example:
  `for p in $(seq 0 40); do curl -s "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_id=MONDO_0007915&size=100&page=$p" -o catalog/a_$p.json; done`
  (stop when a page has no `associations`). The article used pages downloaded on 2026-11-06 (3,623 associations).
- `<khun dir>`: Supplementary Data 2 and 3 of Khunsriraksakul et al. 2023 (Nat Commun 14:668), saved as `MOESM5.xlsx` and `MOESM6.xlsx`.
- `<locus_master.tsv>`: the locus table (one row per locus; columns used: `code`, `label`, `known_novel`, `chr`, `start`, `end`, `lead_snp`, `lead_snp_pos`). Only rows with `known_novel = novel` are checked.
- `novelty_check/ld/leads.tsv` (for `ld_partners.py`): `code`, `label`, `known_novel`, `chr`, `lead_snp`, `lead_pos`, `alt_snp`, `alt_pos` (alt = SNV used when the lead is not in the panel).
- LD panel: the merged Hispanic/Latino genotype panel of the association analyses (8,484 individuals, GRCh37, IDs `chr:pos:ref:alt`). Not included.

prior_reports.py also queries the Ensembl GRCh37 REST API (rsID positions), the GWAS Catalog REST API v2 (study records) and Europe PMC (publication dates). It caches the answers in `novelty_check/cache/`.

## Software

- Python 3 (run with 3.12): standard library only for `define_loci.py`. `openpyxl` for `prior_reports.py`.
- PLINK v1.9 for clumping and LD (`--clump`, `--r2`, `--ld`). The locus check run used PLINK v1.9.0-b.7.11. The cluster LD steps used the `plink2/1.90b3w` module (PLINK 1.9).
- LYNXgwas reference class: Java 17 (compiles with `javac`).

## How to run

Locus definition, for one meta-analysis:
```
python define_loci.py define --gwas path/to/his_metal.tsv --chr Chromosome --pos Position --p P-value --id MarkerName \
    --bfile path/to/refpanel/Hispanic --plink plink --out hisp5_metal_loci.tsv [--compare path/to/previous_loci.tsv]
```
Check a manual split of one locus into parts:
```
python define_loci.py check-split --bfile path/to/refpanel/Hispanic --plink plink --chr 6 \
    --regions 36000000-36300000,36600000-36900000
```
Novelty check:
```
cd novelty_check/ld
python3 ld_partners.py path/to/panel/Hispanic_8484           # needs leads.tsv here; writes leads_panel.tsv, ld_r2_0.6.ld
python ld_partners_table.py ld_partners.tsv.gz
cd ..
python -I -X utf8 prior_reports.py path/to/catalog path/to/khun path/to/locus_master.tsv ld/ld_partners.tsv.gz
cp results/hits_for_ld.tsv ld/pairs.tsv && (cd ld && python3 pair_ld.py path/to/panel/Hispanic_8484)
python -I -X utf8 prior_reports.py path/to/catalog path/to/khun path/to/locus_master.tsv ld/ld_partners.tsv.gz ld/pair_ld.tsv
```
The second `prior_reports.py` run adds the LD of the pairs computed by `pair_ld.py`.

## Key parameters (article values; defaults of `define_loci.py`)

| Parameter | Value |
|---|---|
| Index (lead) P, `--lead-p` (`--clump-p1`) | 5e-8 |
| Secondary P, `--clump-p2` (also the pre-filter) | 5e-3 |
| Clumping r2, `--clump-r2` | 0.6 |
| Clumping window, `--clump-kb` | 250 kb |
| Merge clumps closer than, `--merge-bp` | 250 kb |
| Padding for locus-level analyses, `--padding-bp` | 200 kb each side |
| Split rule (`check-split`) | parts >= 250 kb apart and r2 < 0.2 between them (10 random variants per part, seed 42) |
| Novelty window | inside the locus bounds or within 500 kb of our lead |
| LD for novelty | merged Hispanic/Latino panel (8,484); "same signal" in `prior_reports.py` = r2 >= 0.5 |

## Outputs

- `define_loci.py define`: `<out>.tsv` with `genomic_locus`, `meta_chr`, `meta_start`, `meta_end`, `size_bp`, `top_snp`, `top_p`, `n_snps`, `padded_start`, `padded_end`. With `--compare`, also `<out>.compare.tsv` (previous locus, reproduced locus, identical yes/no).
- `prior_reports.py`: `results/novel_loci_prior_reports.xlsx` (README, Summary per locus, Catalog hits, Khunsriraksakul 2023 hits) and `results/hits_for_ld.tsv` (pairs still needing LD).

## Notes

- **How known and novel were decided.** The known/novel call began with a curated list of reported SLE loci: the compilation of Fazel-Najafabadi et al. (genome-wide significant non-HLA index variants of 76 SLE studies) and the East Asian meta-analysis of Yin et al. A locus was known when a variant in LD with its lead (r2 >= 0.6 in the Hispanic/Latino genotypes, within 500 kb) had reached P < 5e-8 for SLE in a single-trait study. That comparison was curated by hand and is not a script in this folder. `prior_reports.py` is the follow-up check of the loci called novel. It searches all SLE associations in the GWAS Catalog and the multi-trait study of Khunsriraksakul et al. 2023 within 500 kb, and reports their LD with our lead in the merged Hispanic/Latino panel. It treats r2 >= 0.5 as "same signal" and also lists the earliest report. The final verdicts in the Methods (multi-trait and cross-trait analyses not counted) were made from this workbook.
- **The final locus list was curated.** It combines the locus calls of the His-METAL, His-MR-MEGA, nine-cohort METAL and nine-cohort MR-MEGA analyses, followed by manual merges and splits (validated with `check-split`). The scripts define loci for one meta-analysis at a time.
- The original `prior_reports.py` read the locus table and the LD files from fixed relative paths. Here they are command-line arguments; nothing else changed. `ld_partners_table.py` is the LD part of the original `coding_ld_search.py`, copied without change. The coding-variant (VEP) annotation of that script is not used by the novelty check and is left out. `ld_partners.py` and `pair_ld.py` took the panel path from a fixed cluster path and now take it as the first argument.
- The LYNXgwas copy differs from the commit in one line: a fallback PLINK path containing a user directory was replaced with `path/to/plink.exe`.
- `prior_reports.py` reads `snp_allele` entries as objects with an `rs_id` field, which was the GWAS Catalog API v2 format on 2026-11-06. If the API format changes, that parser needs adjusting.
