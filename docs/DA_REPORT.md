# cohort_70 Differential Abundance Report (Final Verified — 48/48 Complete)

Contrast: **Pooled IBD (n = 50) vs Control (n = 20)**, 10% prevalence filter, plus covariate-adjusted (`age + sex`, `age + sex + center`) and subtype (`CD vs Control`, `UC vs Control`) sensitivity models.

## 1. Completion Status
- **48 / 48 multiverse grid combinations complete and verified** (4 sequence processors × 2 taxonomies × 6 DA methods).
- **8 / 8 standalone taxonomy tables complete and verified** in `docs/da_results_windows/` (`DADA2`, `Mothur`, `Deblur`, `UNOISE3` × `SILVA v138.2` + `GTDB r232`).
- **24 covariate-adjusted & subtype DA runs complete** (extracted into `docs/da_results_adjusted/`).
- **8 publication-grade DA figures generated** in `results/figures/da/`.

## 2. Primary 48-Combination Results (Pooled IBD vs Control, Unadjusted, q < 0.05)

| DA Method | DADA2 | Mothur | Deblur | UNOISE3 |
| --- | --- | --- | --- | --- |
| ALDEx2 | 0 / 266 | 0 / 362 | 0 / 321 | 0 / 607 |
| ANCOM-BC2 | 0 / 178 | 0 / 239 | 0 / 225 | 0 / 426 |
| DESeq2 | 1 / 266 | 12 / 362 | 0 / 321 | 6 / 607 |
| LinDA | 0 / 266 | 1 / 362 | 1 / 321 | 1 / 607 |
| MaAsLin2 | 0 / 239 | 1 / 332 | 0 / 296 | 0 / 559 |
| LEfSe | 10 clades | 20 clades | 19 clades | 17 clades |

*(SILVA and GTDB yield identical feature-level counts for q-value methods; genus/species annotations and LEfSe clade counts differ by database — see `docs/da_results_windows/combinations_48_summary.csv`.)*

### ANCOM-BC2 Sensitivity Filter Impact
| Sequence Method | Tested | Raw (no ss filter) | Robust (passed ss) |
| --- | --- | --- | --- |
| DADA2 | 178 | 18 | 0 |
| Mothur | 239 | 15 | 0 |
| Deblur | 225 | 27 | 0 |
| UNOISE3 | 426 | 46 | 0 |

## 3. Key Findings
1. **Conservative vs Liberal Methods:** `ALDEx2` (0 hits across all 4 pipelines) and sensitivity-filtered `ANCOM-BC2` (0 robust hits across all 4 pipelines) are the most conservative. `DESeq2` calls 0–12 hits (Mothur: 12, UNOISE3: 6, DADA2: 1, Deblur: 0) and flags *Enterocloster*, *Acidaminococcus*, *Fusobacterium*, and *Citrobacter* higher in IBD, though sparse-count extreme fold changes (`|log2FC| > 10`) require caution (see `da_07_deseq2_fc_diagnostics.png`).
2. **Highest Cross-Pipeline Consensus:** *Anthropogastromicrobium* (GTDB) / *Lachnospiraceae ND3007 group* (SILVA) is consistently depleted in IBD across Mothur (`DESeq2`, `LinDA`, `MaAsLin2`), Deblur (`LinDA`), and UNOISE3 (`LinDA`).
3. **Center Confounding:** Adjusting for `age + sex + center` substantially shifts raw `ANCOM-BC2`, `DESeq2`, and `MaAsLin2` hit counts across both pooled IBD and CD/UC subtype contrasts (`da_05_adjusted_subtype_sensitivity.png`).
4. **Effect-Size Concordance:** Within-pipeline Spearman correlations across DA methods are summarized in `results/comparisons/da_concordance_summary.csv` and visualized in `da_04_method_concordance_matrix.png`.

### Total Significant Calls Across Adjusted & Subtype Models (Sum across 6 DA entries)
| denoiser | CD_adjusted_center | CD_unadjusted | IBD_adjusted | IBD_adjusted_center | UC_adjusted_center | UC_unadjusted |
| --- | --- | --- | --- | --- | --- | --- |
| DADA2 | 0 | 23 | 25 | 1 | 1 | 6 |
| Deblur | 2 | 13 | 25 | 3 | 4 | 4 |
| Mothur | 8 | 22 | 19 | 5 | 2 | 6 |
| UNOISE3 | 20 | 50 | 38 | 16 | 0 | 15 |

## 4. Generated Differential Abundance Figures (`results/figures/da/`)
1. `da_01_48combo_heatmap.png` — 48-combination significant feature heatmap + ANCOM-BC2 sensitivity panel
2. `da_02_volcano_grid.png` — 4×5 Volcano plot grid across sequence processors × DA methods
3. `da_03_lefse_lda_silva_gtdb.png` — 4×2 LEfSe LDA diverging bar plots (SILVA v138.2 & GTDB r232)
4. `da_04_method_concordance_matrix.png` — Pairwise Spearman ρ effect-size concordance matrices
5. `da_05_adjusted_subtype_sensitivity.png` — Unadjusted vs Age+Sex vs Age+Sex+Center & CD/UC subtype heatmaps
6. `da_06_genus_consensus_bubble.png` — Cross-pipeline genus consensus bubble plot (GTDB r232)
7. `da_07_deseq2_fc_diagnostics.png` — DESeq2 sparse-count & extreme log2FC diagnostic
8. `da_08_ancombc2_sensitivity_filter.png` — ANCOM-BC2 raw vs robust sensitivity filter across all models
