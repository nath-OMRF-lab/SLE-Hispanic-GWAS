# 07 - Enhancer-gene window scan (scE2G)

## What this step does in the article
Scans published single-cell enhancer-gene links (scE2G, Sheth, Qiu et al.) of 31 immune cell types in windows of
250, 200, 150, 100 and 50 kb on each side of the lead SNPs of the 106 non-HLA loci. Per window it gives each cell
type's fold enrichment against random windows, a specificity test against the other cell types, the best gene of each
locus and the consensus scE2G gene. Results feed Methods and Supplemental Methods "enhancer-gene window scan", Results
(cell types and target genes), Figure 4, Supplementary Table ST15, Supplementary Figure S10 and the scE2G gene column
of Table 3.

## Folder contents
| Path | Role |
|---|---|
| `data_prep/build_sce2g_pack.py` | downloads the public scE2G_multiome predictions per cell type and writes `manifest.json` |
| `data_prep/compact_sce2g.py` | keeps links with E2G.Score.qnorm >= 0.177, lifts GRCh38 -> GRCh37 (called by the script above) |
| `article_analysis/sce2g_window_scan.py` | the window scan, permutation tests, best and consensus genes; writes ST15 and the Figure 4 data |

## Inputs
| Input | Format |
|---|---|
| scE2G predictions | downloaded by `build_sce2g_pack.py` from https://data.broadinstitute.org/scE2Gpredictions/ (`PBMC_9_Cell_Types`, `BMMC_22_Cell_Types`; `pairs.E2G.scE2G_multiome.res.<cell type>.tsv.gz`) |
| UCSC chain | `hg38ToHg19.over.chain.gz` (hgdownload.soe.ucsc.edu) |
| Locus table | TSV with header: `code label known_novel chr start end lead_snp lead_snp_pos nearest_pc_gene` (107 loci, GRCh37; Supplementary Tables ST5/ST6). The script expects exactly one locus with its lead SNP in the HLA region (Loc-46) |
| Gene-prioritization workbook | Supplementary Table ST16 (xlsx), sheet `Table 3 - All 107 Loci`, header row starting with `Locus Code`, column `COLOC Gene (H4)`; used only to compare the consensus scE2G gene with the COLOC gene (step 06) |

After `build_sce2g_pack.py`, the scE2G folder holds `manifest.json` (cell types: `id`, `label`, `group`, `lineage`,
`file`) and one gzipped TSV per cell type with columns `chr start end class gene tss self_promoter e2g e2g_raw abc
kendall arc start38 end38 tss38` (GRCh37 positions; `e2g` = E2G.Score.qnorm).

## Software
- Python 3 with numpy, pandas, scipy, openpyxl (scan); pyliftover (data preparation).
  Versions in the environment where the scan was run: Python 3.12.10, numpy 2.5.1, pandas 3.0.3, scipy 1.18.0,
  openpyxl 3.1.5, pyliftover 0.4.1.

## How to run
```bash
python data_prep/build_sce2g_pack.py hg38ToHg19.over.chain.gz --out sce2g --work sce2g_raw
python -I article_analysis/sce2g_window_scan.py out/ locus_master.tsv sce2g/ Supplementary_Table_ST16.xlsx
```

## Key parameters (article values)
| Parameter | Value |
|---|---|
| Cell types | 31 (9 PBMC, 22 bone marrow); islet cell types downloaded but not used |
| Link threshold | E2G.Score.qnorm >= 0.177 (scE2G_multiome recall threshold) |
| Self-promoter links | left out |
| HLA region | chr6 29,244,219-33,855,604 (region of Loc-46); Loc-46 left out, so 106 loci |
| Windows | lead SNP +/- 250, 200, 150, 100, 50 kb; an element counts when it overlaps the window |
| Best score S(l,c) | highest E2G score of cell type c's links overlapping the window of locus l (0 if none) |
| Best gene / ties | target of the highest-scoring link over the 31 cell types; ties: higher ABC score, then gene name |
| Consensus gene / ties | best gene in the most windows; ties: higher mean score in those windows, then the larger window |
| Permutation bins | 5 kb, sliding window maximum |
| Random windows | B = 2,000 sets, seed 20261102, same chromosome, > 1 Mb from all 107 loci, outside the HLA region |
| Fold enrichment | M_c / mean of M_c over the random sets; P = (1 + #{M_c(b) >= M_c}) / (1 + B) |
| Specificity | T_c = F_c - mean fold of the 31 cell types vs the same in each random set; BH over 31 cell types per window; significant at q < 0.05 |

## Outputs
- `out/sce2g_window_scan.xlsx`: Supplementary Table ST15 (sheets Overview, Best gene per round, Cell types by window,
  Stats +/-W kb, Cell types per round, Cell type q matrix, Detail)
- `out/plot_data.js`: per-window cell-type statistics and per-locus best genes and scores, the data drawn in Figure 4
  and Supplementary Figure S10

## Notes and caveats
- MAGMA is not reported in the article, and no result of the scE2G + MAGMA Snakemake pipeline is described in the
  Methods or Results. That pipeline (fine-mapping, variant-to-gene linking, MAGMA with the 1000 Genomes AMR
  reference) is therefore not included. Its cell-type definitions table is not needed: the 31 cell types are listed in
  `build_sce2g_pack.py`.
- Exception: the "scE2G Gene (Score)" column of Supplementary Table ST16 still comes from that Snakemake pipeline
  (the single SNP-cell type pair with the highest score among the lead and fine-mapped SNPs of a locus). It is not the
  consensus scE2G gene defined in the Methods and listed in ST15 and Table 3; at Loc-5, for example, ST16 lists RPAP2
  and ST15 lists GFI1. See the open question in the report.
- The files used for the article were later stored with GRCh38 positions as offsets (`d38 dtss38 dlen38` instead of
  `start38 end38 tss38`). The scan reads only GRCh37 columns, so the results do not change.
- The Figure 4 drawing (D3 page rendered to PNG) is not included; it only draws `plot_data.js`.
- No data are distributed here.
