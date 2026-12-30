# MicrobiomePilot — Final Multiverse Pipeline Report

**Repository:** `Laila9445/MicrobiomePilot`  
**Cohort:** 70 IBD/Control samples (Pooled IBD = 50 [CD + UC], Control = 20) + Mock-12 (`Extreme.1`) ground-truth community  
**Status:** All 8 Cohort-70 taxonomy tables, 12/12 Mock-12 taxonomy evaluations, 6/6 full-depth Mock-12 sequence recovery runs, 6/6 guardrail tests, all 48 core DA combinations, adjusted/subtype sensitivity runs, executed notebook, and all 17 final figures are complete and verified.

---

## 1. Executive Summary
- **Standardized Inputs, Guardrails & QC Routing:** 70/70 cohort samples passed trimmed QC (`PASS_UNCHANGED`). 6/6 negative guardrail tests pass (`tests/test_input_guardrails.py`), `templates/manifest_template.csv` is provided, and `docs/SCRIPT_IO_CONTRACTS.md` + `scripts/run_stage1.ps1` document cross-platform execution.
- **Area A (Cohort-70 Sequence Processing):** All 4 standardized feature tables (DADA2, Mothur, Deblur, UNOISE3) are verified.
- **Area B (Mock-12 Benchmark — 3×2 Sequence + 12/12 Taxonomy):** Full-depth DADA2, Mothur, and UNOISE3 on BOTH pipeline-trimmed and Trimmomatic reads achieve **99.91%–99.985% exact read recovery** and **99.91%–99.98% synonym-aware read-weighted genus accuracy** across SILVA v138.2 and GTDB r232.
- **Taxonomy (8/8 Cohort-70 Tables Complete):** All 4 sequence processors × `SILVA v138.2` & `GTDB r232` are verified in `docs/da_results_windows/`.
- **Area C (Differential Abundance Multiverse — 48/48 Complete):** All 48 core combinations + adjusted (`age + sex`, `age + sex + center`) and subtype (`CD`, `UC`) runs are complete. *Anthropogastromicrobium* (GTDB) / *Lachnospiraceae ND3007 group* (SILVA) shows the strongest cross-pipeline and cross-method consensus (depleted in IBD).

---

## 2. Guardrail Validation Tests & QC Routing Summary
| Guardrail Test | Result |
| --- | --- |
| valid_baseline | PASS |
| catch_duplicate_sample_ids | PASS |
| catch_repeated_subject_ids | PASS |
| catch_missing_fastq | PASS |
| catch_metadata_mismatch | PASS |
| catch_mock_disease_da | PASS |

| dataset | input_stage | qc_status | n_samples |
| --- | --- | --- | --- |
| cohort_70 | raw | PROCESS_REQUIRED | 70 |
| cohort_70 | trimmed | PASS_UNCHANGED | 70 |
| mock_12 | raw | PROCESS_REQUIRED | 1 |
| mock_12 | trimmed | PASS_UNCHANGED | 1 |
| mock_12 | trimmomatic_paired | PROCESS_REQUIRED | 1 |

## 3. Area A — Cohort-70 Sequence Processing
| sequence_method | feature_type | n_samples | n_features | features_ge10pct_prevalence | raw_read_pairs | trimmed_input_pairs | final_table_counts | retention_from_trimmed_pct | retention_from_raw_pct | sparsity_zero_pct | median_sample_depth | min_sample_depth | max_sample_depth | min_seq_len | median_seq_len | max_seq_len | unique_230bp_prefixes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DADA2 | ASV | 70 | 3605 | 266 | 2861410 | 2575317 | 2336207 | 90.72 | 81.65 | 96.05 | 35300.50 | 4227 | 62060 | 230 | 253 | 357 | 3578 |
| Mothur | OTU_97 | 70 | 2772 | 362 | 2861410 | 2575317 | 2217000 | 86.09 | 77.48 | 93.62 | 33119.50 | 4688 | 59212 | 240 | 253 | 260 | 2769 |
| Deblur | ESV_230bp | 70 | 1816 | 321 | 2861410 | 2575317 | 1547220 | 60.08 | 54.07 | 92.45 | 23106 | 1382 | 42076 | 230 | 230 | 230 | 1816 |
| UNOISE3 | ZOTU | 70 | 1361 | 607 | 2861410 | 2575317 | 2291874 | 88.99 | 80.10 | 84.17 | 33620 | 848 | 64889 | 207 | 253 | 256 | 1352 |

## 4. Area B — Mock-12 (`Extreme.1`) Recovery & Taxonomy Accuracy
### Full-Depth Sequence Recovery (100% ID via `vsearch --usearch_global --strand both`)
| run | features | exact | near_97 | unmatched | total_reads | pct_reads_exact | pct_reads_near_97 | pct_reads_unmatched |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DADA2 (Trimmed) | 28 | 23 | 1 | 4 | 1307474 | 99.98 | 0.00 | 0.02 |
| DADA2 (Trimmomatic) | 19 | 17 | 1 | 1 | 1710343 | 99.96 | 0.03 | 0.01 |
| Mothur (Trimmed) | 35 | 21 | 2 | 12 | 1203274 | 99.98 | 0 | 0.01 |
| Mothur (Trimmomatic) | 61 | 22 | 6 | 33 | 1548804 | 99.93 | 0.01 | 0.06 |
| UNOISE3 (Trimmed) | 27 | 21 | 1 | 5 | 1319701 | 99.98 | 0.00 | 0.02 |
| UNOISE3 (Trimmomatic) | 36 | 21 | 1 | 14 | 1591137 | 99.91 | 0.00 | 0.09 |

### Subsampled (from `docs/mock_subsample/recovery_summary.csv`)
| method | features | exact | near_97 | unmatched | pct_reads_exact | pct_reads_unmatched | genera_of_11 | species_of_26 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DADA2 | 12 | 12 | 0 | 0 | 100 | 0 | 4 | 9 |
| UNOISE3 | 18 | 17 | 0 | 1 | 100 | 0.04 | 5 | 13 |
| Mothur | 528 | 15 | 76 | 437 | 99.10 | 0.71 | 7 | 15 |

### Taxonomy Accuracy — SILVA v138.2 vs GTDB r232 (vs `source/taxonomy.tsv`)
| run | database | features | genus_assigned | pct_genus_assigned | strict_tp_genera | syn_tp_genera | expected_genera | syn_fp_genera | syn_precision | syn_recall | syn_f1 | strict_tp_reads_pct | syn_tp_reads_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DADA2 (Trimmed) | SILVA v138.2 | 28 | 26 | 92.90 | 7 | 9 | 11 | 2 | 0.82 | 0.82 | 0.82 | 95.63 | 99.98 |
| DADA2 (Trimmed) | GTDB r232 | 28 | 27 | 96.40 | 5 | 7 | 11 | 4 | 0.64 | 0.64 | 0.64 | 57.56 | 99.98 |
| DADA2 (Trimmomatic) | SILVA v138.2 | 19 | 18 | 94.70 | 5 | 5 | 11 | 0 | 1 | 0.46 | 0.62 | 95.32 | 99.98 |
| DADA2 (Trimmomatic) | GTDB r232 | 19 | 19 | 100 | 4 | 5 | 11 | 1 | 0.83 | 0.46 | 0.59 | 59.40 | 99.98 |
| Mothur (Trimmed) | SILVA v138.2 | 35 | 29 | 82.90 | 8 | 9 | 11 | 6 | 0.60 | 0.82 | 0.69 | 95.87 | 99.98 |
| Mothur (Trimmed) | GTDB r232 | 35 | 34 | 97.10 | 5 | 8 | 11 | 10 | 0.44 | 0.73 | 0.55 | 57.08 | 99.98 |
| Mothur (Trimmomatic) | SILVA v138.2 | 61 | 50 | 82 | 8 | 9 | 11 | 17 | 0.35 | 0.82 | 0.49 | 95.81 | 99.94 |
| Mothur (Trimmomatic) | GTDB r232 | 61 | 60 | 98.40 | 5 | 8 | 11 | 27 | 0.23 | 0.73 | 0.35 | 57.17 | 99.94 |
| UNOISE3 (Trimmed) | SILVA v138.2 | 27 | 24 | 88.90 | 6 | 7 | 11 | 2 | 0.78 | 0.64 | 0.70 | 95.75 | 99.98 |
| UNOISE3 (Trimmed) | GTDB r232 | 27 | 26 | 96.30 | 4 | 6 | 11 | 4 | 0.60 | 0.55 | 0.57 | 57.02 | 99.98 |
| UNOISE3 (Trimmomatic) | SILVA v138.2 | 36 | 25 | 69.40 | 6 | 7 | 11 | 3 | 0.70 | 0.64 | 0.67 | 95.59 | 99.91 |
| UNOISE3 (Trimmomatic) | GTDB r232 | 36 | 33 | 91.70 | 4 | 6 | 11 | 7 | 0.46 | 0.55 | 0.50 | 57.34 | 99.91 |

## 5. Cohort-70 Taxonomy Tables (8 / 8 Complete)
| Sequence Method | Taxonomy DB | File | Features | Status |
| --- | --- | --- | --- | --- |
| DADA2 | SILVA | docs/da_results_windows/DADA2_taxonomy_SILVA.tsv | 3605 | VERIFIED |
| DADA2 | GTDB | docs/da_results_windows/DADA2_taxonomy_GTDB.tsv | 3605 | VERIFIED |
| Mothur | SILVA | docs/da_results_windows/Mothur_taxonomy_SILVA.tsv | 2772 | VERIFIED |
| Mothur | GTDB | docs/da_results_windows/Mothur_taxonomy_GTDB.tsv | 2772 | VERIFIED |
| Deblur | SILVA | docs/da_results_windows/Deblur_taxonomy_SILVA.tsv | 1816 | VERIFIED |
| Deblur | GTDB | docs/da_results_windows/Deblur_taxonomy_GTDB.tsv | 1816 | VERIFIED |
| UNOISE3 | SILVA | docs/da_results_windows/UNOISE3_taxonomy_SILVA.tsv | 1361 | VERIFIED |
| UNOISE3 | GTDB | docs/da_results_windows/UNOISE3_taxonomy_GTDB.tsv | 1361 | VERIFIED |

## 6. Area C — Differential Abundance (48 / 48 Complete)
| sequence_method | taxonomy | da_method | tested | significant | higher_in_IBD | higher_in_Control |
| --- | --- | --- | --- | --- | --- | --- |
| DADA2 | SILVA | ALDEx2 | 266 | 0 | 0 | 0 |
| DADA2 | SILVA | ANCOM-BC2 | 178 | 0 | 0 | 0 |
| DADA2 | SILVA | DESeq2 | 266 | 1 | 1 | 0 |
| DADA2 | SILVA | LinDA | 266 | 0 | 0 | 0 |
| DADA2 | SILVA | MaAsLin2 | 239 | 0 | 0 | 0 |
| DADA2 | SILVA | LEfSe | — | 10 | 5 | 5 |
| DADA2 | GTDB | ALDEx2 | 266 | 0 | 0 | 0 |
| DADA2 | GTDB | ANCOM-BC2 | 178 | 0 | 0 | 0 |
| DADA2 | GTDB | DESeq2 | 266 | 1 | 1 | 0 |
| DADA2 | GTDB | LinDA | 266 | 0 | 0 | 0 |
| DADA2 | GTDB | MaAsLin2 | 239 | 0 | 0 | 0 |
| DADA2 | GTDB | LEfSe | — | 10 | 5 | 5 |
| Mothur | SILVA | ALDEx2 | 362 | 0 | 0 | 0 |
| Mothur | SILVA | ANCOM-BC2 | 239 | 0 | 0 | 0 |
| Mothur | SILVA | DESeq2 | 362 | 12 | 10 | 2 |
| Mothur | SILVA | LinDA | 362 | 1 | 0 | 1 |
| Mothur | SILVA | MaAsLin2 | 332 | 1 | 0 | 1 |
| Mothur | SILVA | LEfSe | — | 20 | 6 | 14 |
| Mothur | GTDB | ALDEx2 | 362 | 0 | 0 | 0 |
| Mothur | GTDB | ANCOM-BC2 | 239 | 0 | 0 | 0 |
| Mothur | GTDB | DESeq2 | 362 | 12 | 10 | 2 |
| Mothur | GTDB | LinDA | 362 | 1 | 0 | 1 |
| Mothur | GTDB | MaAsLin2 | 332 | 1 | 0 | 1 |
| Mothur | GTDB | LEfSe | — | 14 | 6 | 8 |
| Deblur | SILVA | ALDEx2 | 321 | 0 | 0 | 0 |
| Deblur | SILVA | ANCOM-BC2 | 225 | 0 | 0 | 0 |
| Deblur | SILVA | DESeq2 | 321 | 0 | 0 | 0 |
| Deblur | SILVA | LinDA | 321 | 1 | 0 | 1 |
| Deblur | SILVA | MaAsLin2 | 296 | 0 | 0 | 0 |
| Deblur | SILVA | LEfSe | — | 19 | 8 | 11 |
| Deblur | GTDB | ALDEx2 | 321 | 0 | 0 | 0 |
| Deblur | GTDB | ANCOM-BC2 | 225 | 0 | 0 | 0 |
| Deblur | GTDB | DESeq2 | 321 | 0 | 0 | 0 |
| Deblur | GTDB | LinDA | 321 | 1 | 0 | 1 |
| Deblur | GTDB | MaAsLin2 | 296 | 0 | 0 | 0 |
| Deblur | GTDB | LEfSe | — | 21 | 13 | 8 |
| UNOISE3 | SILVA | ALDEx2 | 607 | 0 | 0 | 0 |
| UNOISE3 | SILVA | ANCOM-BC2 | 426 | 0 | 0 | 0 |
| UNOISE3 | SILVA | DESeq2 | 607 | 6 | 6 | 0 |
| UNOISE3 | SILVA | LinDA | 607 | 1 | 0 | 1 |
| UNOISE3 | SILVA | MaAsLin2 | 559 | 0 | 0 | 0 |
| UNOISE3 | SILVA | LEfSe | — | 17 | 9 | 8 |
| UNOISE3 | GTDB | ALDEx2 | 607 | 0 | 0 | 0 |
| UNOISE3 | GTDB | ANCOM-BC2 | 426 | 0 | 0 | 0 |
| UNOISE3 | GTDB | DESeq2 | 607 | 6 | 6 | 0 |
| UNOISE3 | GTDB | LinDA | 607 | 1 | 0 | 1 |
| UNOISE3 | GTDB | MaAsLin2 | 559 | 0 | 0 | 0 |
| UNOISE3 | GTDB | LEfSe | — | 19 | 8 | 11 |

## 7. Figures & Visual Diagnostics (17 / 17)
### Area A — Cohort-70 Sequence Processing Overview
![Area A — Cohort-70 Sequence Processing Overview](../results/figures/benchmark/bench_01_seq_processing_overview.png)
*Total features, read retention %, and features passing the 10% prevalence filter across DADA2, Mothur, Deblur, and UNOISE3.*

### Area B — Mock-12 (Extreme.1) Sequence Recovery (3×2 Matrix)
![Area B — Mock-12 (Extreme.1) Sequence Recovery (3×2 Matrix)](../results/figures/benchmark/bench_02_mock12_recovery.png)
*Full-depth (DADA2, Mothur, UNOISE3 × Pipeline-Trimmed & Trimmomatic) and subsampled recovery against expected Mock-12 sequences.*

### Area B — Mock-12 Taxonomy Accuracy (SILVA v138.2 vs GTDB r232)
![Area B — Mock-12 Taxonomy Accuracy (SILVA v138.2 vs GTDB r232)](../results/figures/benchmark/bench_03_mock12_taxonomy_accuracy.png)
*All 12 run × database combinations achieve 99.91–99.98% synonym-aware read-weighted genus accuracy against source/taxonomy.tsv.*

### Synthesis — Cohort-70 CLR-PCA (Subtype vs Study Center)
![Synthesis — Cohort-70 CLR-PCA (Subtype vs Study Center)](../results/figures/benchmark/bench_04_pca_cohort70_all_pipelines.png)
*CLR-PCA across all 4 pipelines colored by disease subtype vs study center with PERMANOVA R² and p-values (center explains 1.49×–1.65× more variance than subtype).*

### Synthesis — Mock-12 Genus Confusion Matrices & Detection Heatmap
![Synthesis — Mock-12 Genus Confusion Matrices & Detection Heatmap](../results/figures/benchmark/bench_05_mock12_confusion_matrices.png)
*2×2 genus-level TP/FP/FN/TN confusion matrices (SILVA v138.2) plus per-genus recovery across all 12 pipeline × trim × taxonomy combinations.*

### Synthesis — Cohort-70 Top 25 Genera Heatmap
![Synthesis — Cohort-70 Top 25 Genera Heatmap](../results/figures/benchmark/bench_06_top25_genera_heatmap.png)
*Ward-clustered row Z-score heatmap of the top 25 genera (DADA2 + SILVA v138.2) annotated by disease subtype and study center.*

### Synthesis — Alpha Diversity Across All 4 Pipelines
![Synthesis — Alpha Diversity Across All 4 Pipelines](../results/figures/benchmark/bench_07_alpha_diversity.png)
*Observed features, Shannon, and Simpson diversity comparing Control, Crohn's, and UC across DADA2, Mothur, Deblur, and UNOISE3.*

### Synthesis — Beta-Diversity (Bray-Curtis) Concordance
![Synthesis — Beta-Diversity (Bray-Curtis) Concordance](../results/figures/benchmark/bench_08_beta_diversity_concordance.png)
*Mantel-style Pearson r correlation across all 2,415 sample pairs (DADA2 vs Deblur r=0.984, Deblur vs UNOISE3 r=0.968, DADA2 vs UNOISE3 r=0.938).*

### Synthesis — Master Benchmarking Scorecard
![Synthesis — Master Benchmarking Scorecard](../results/figures/benchmark/bench_09_master_benchmark_scorecard.png)
*Normalized summary scorecard comparing DADA2, Mothur, Deblur, and UNOISE3 across 9 quantitative Cohort-70, Mock-12, and DA criteria.*

### DA-1 — All 48 Combinations Heatmap
![DA-1 — All 48 Combinations Heatmap](../results/figures/da/da_01_48combo_heatmap.png)
*Significant features/clades across 4 sequence processors × 2 taxonomies × 6 DA methods, plus ANCOM-BC2 raw vs sensitivity-filtered counts.*

### DA-2 — Multi-Pipeline Volcano Grid
![DA-2 — Multi-Pipeline Volcano Grid](../results/figures/da/da_02_volcano_grid.png)
*Effect size vs −log10(q) for all 4 sequence processors × 5 q-value DA methods.*

### DA-3 — LEfSe LDA Biomarkers (SILVA & GTDB)
![DA-3 — LEfSe LDA Biomarkers (SILVA & GTDB)](../results/figures/da/da_03_lefse_lda_silva_gtdb.png)
*Top 12 exploratory clades per sequence processor and taxonomy database enriched in IBD vs Control.*

### DA-4 — Within-Pipeline Effect-Size Concordance
![DA-4 — Within-Pipeline Effect-Size Concordance](../results/figures/da/da_04_method_concordance_matrix.png)
*Pairwise Spearman ρ correlation of effect sizes across DA methods within each sequence processor.*

### DA-5 — Covariate Adjustment & Subtype Sensitivity
![DA-5 — Covariate Adjustment & Subtype Sensitivity](../results/figures/da/da_05_adjusted_subtype_sensitivity.png)
*Significant feature counts across Unadjusted, Age+Sex, and Age+Sex+Center models for Pooled IBD, CD, and UC.*

### DA-6 — Cross-Pipeline Genus Consensus (GTDB r232)
![DA-6 — Cross-Pipeline Genus Consensus (GTDB r232)](../results/figures/da/da_06_genus_consensus_bubble.png)
*Genera flagged by ≥2 sequence processors across contrasts and covariate models.*

### DA-7 — DESeq2 Sparse-Count & Fold-Change Diagnostics
![DA-7 — DESeq2 Sparse-Count & Fold-Change Diagnostics](../results/figures/da/da_07_deseq2_fc_diagnostics.png)
*Relationship between |log2FC| and sample prevalence highlighting extreme sparse-count artefacts.*

### DA-8 — ANCOM-BC2 Sensitivity Filter Impact
![DA-8 — ANCOM-BC2 Sensitivity Filter Impact](../results/figures/da/da_08_ancombc2_sensitivity_filter.png)
*Comparison of raw vs sensitivity-filtered (passed_ss & diff_robust) ANCOM-BC2 hits across all models.*

---

## 8. Conclusion & Recommendations
1. **DADA2 leads on precision across trims:** On full-depth Trimmomatic Mock-12, DADA2 yields 19 ASVs with only **1 unmatched ASV (0.015% reads)** and **1.000 genus precision** on SILVA v138.2. Mothur with `split.abund(cutoff=1)` recovers 99.93%–99.985% exact reads cleanly.
2. **Database nomenclature explains strict SILVA vs GTDB differences:** Strict GTDB accuracy is ~57–59% vs ~95–96% for SILVA due to modern genus splits (`Phocaeicola↔Bacteroides`, `Specibacter↔Paraprevotella`, `Allocoprococcus↔Coprococcus`, `Agathobacter↔Eubacterium`, `Segatella↔Prevotella`, `Anaerocolumna/Thomasclavelia↔Clostridium`), jumping to **99.91–99.98%** when synonym-mapped.
3. **Sensitivity filtering & sparsity checks are essential:** Raw `ANCOM-BC2` calls 15–46 hits per pipeline, but **0 survive sensitivity filtering**. Likewise, several `DESeq2` hits show extreme `|log2FC| > 10` driven by sparse counts.
4. **Report consensus biomarkers & control for Center confounding:** *Anthropogastromicrobium* (*Lachnospiraceae ND3007 group*) is the most reproducible IBD-depleted signal across pipelines and methods; study center strongly affects DA discoveries across pooled IBD and CD/UC subtype analyses.