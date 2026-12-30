# MicrobiomePilot — Core Script I/O Contracts

Standardized 8-item engineering contracts per **Project Brief v2, Section 12.2**.

---

## 1. `tests/test_input_guardrails.py`
| Item | Contract |
|---|---|
| **Purpose** | Runs 6 automated positive/negative guardrail tests (duplicate sample IDs, repeated subjects simulating `unfiltered_176`/`178`, missing FASTQs, metadata mismatch, mock disease-DA prohibition). |
| **Inputs** | Synthetic temp manifests/FASTQs (self-contained); optional external manifest/metadata tables. |
| **Parameters** | None (default CLI run). |
| **Outputs** | `results/comparisons/guardrail_validation_tests.json` |
| **Dependencies** | Python 3.10+, `pandas`. |
| **Execution** | `python tests/test_input_guardrails.py` |
| **Validation** | All 6 assertions pass and JSON records `"PASS"` for each test key. |
| **Errors** | Raises `AssertionError` and exits non-zero if any guardrail fails to catch an invalid input. |

## 2. `part_3/dada2/run_dada2.R`
| Item | Contract |
|---|---|
| **Purpose** | Executes paired-end DADA2 denoising, merging, chimera removal, and ASV table export with checkpoint reuse. |
| **Inputs** | Sample manifest CSV (`--manifest`), paired trimmed FASTQ files. |
| **Parameters** | `--manifest`, `--dataset` (`cohort_70`/`mock_12`), `--out`, `--threads`, `--project-root`. |
| **Outputs** | `feature_table.csv`, `representative_sequences.fasta`, `read_tracking.csv`, `processing_statistics.csv`, `execution_status.json`, `execution.log`. |
| **Dependencies** | R 4.3+, `dada2` (1.30+). |
| **Execution** | `Rscript part_3/dada2/run_dada2.R --manifest results/mock_12/trimmomatic_mock_12_manifest.csv --dataset mock_12 --out results/mock_12/dada2_trimmomatic --threads 4 --project-root .` |
| **Validation** | `execution_status.json` reports `SUCCESS` and `output_validation.csv` confirms non-empty ASV table matching FASTA IDs. |
| **Errors** | Records failure reason in `execution.log` and `execution_status.json` and exits non-zero. |

## 3. `part_3/mothur/run_mothur.py`
| Item | Contract |
|---|---|
| **Purpose** | Wraps Mothur `v1.48.5` for paired-end assembly, screening, `pre.cluster`, `chimera.vsearch`, and `dgc` 97% OTU clustering; normalizes SRA `.1/.2` `@` headers and Trimmomatic `+` headers. |
| **Inputs** | Manifest CSV (`--manifest`) OR existing `.shared` / `.rep.fasta` (`--cached-shared`, `--cached-fasta`). |
| **Parameters** | `--manifest`, `--out`, `--mothur`, `--threads`, `--cutoff` (default `0.03`), `--force`. |
| **Outputs** | `mothur.dgc.shared`, `mothur_counts.tsv`, `mothur_rep_clean.fasta`, `mothur_rep_header_map.csv`, `execution_status.json`. |
| **Dependencies** | Python 3.10+, `pandas`, `mothur` (`1.48.5`), `vsearch`. |
| **Execution** | `python part_3/mothur/run_mothur.py --manifest "quality control/trimmed_mock_12_manifest.csv" --out results/mock_12/mothur --threads 4 --force` |
| **Validation** | `execution_status.json` reports `SUCCESS` or `EXISTING_VALID`; count rows match FASTA IDs. |
| **Errors** | Raises `CalledProcessError` with Mothur log at `mothur_execution.log`. |

## 4. `part_4/unoise3/run_unoise3.py`
| Item | Contract |
|---|---|
| **Purpose** | Wraps `vsearch` UNOISE3 denoising and `uchime3_denovo` chimera removal to generate ZOTU tables. |
| **Inputs** | Paired trimmed FASTQ manifest (`--dataset mock_12/all`). |
| **Parameters** | `--dataset`, `--out`, `--keep-work`. |
| **Outputs** | `zotu_table.tsv`, `unoise3_*_counts.tsv`, `zotus_clean_headers.fasta`, `uchime3_report.tsv`, `read_tracking.csv`, `run_summary.json`. |
| **Dependencies** | Python 3.10+, `pandas`, `vsearch` (`2.33+`). |
| **Execution** | `python part_4/unoise3/run_unoise3.py --dataset mock_12 --out results/mock_12/unoise3` |
| **Validation** | `run_summary.json` completed; ZOTU headers match abundance matrix index. |
| **Errors** | Exits non-zero with `vsearch` stderr in `logs/`. |

## 5. `part_3/silva/run_silva.R`
| Item | Contract |
|---|---|
| **Purpose** | Assigns taxonomy against SILVA v138.2 genus trainset and exact species database using DADA2 `assignTaxonomy` + `addSpecies`. |
| **Inputs** | Representative FASTA (`--fasta`), YAML config (`--config`), SILVA v138.2 `.fa.gz` reference files. |
| **Parameters** | `--fasta`, `--out`, `--config`, `--threads`. |
| **Outputs** | `taxonomy_silva.tsv`, `taxonomy_bootstraps.tsv`. |
| **Dependencies** | R 4.3+, `dada2`. |
| **Execution** | `Rscript part_3/silva/run_silva.R --fasta input.fasta --out out_dir --config part_3/config.yaml --threads 4` |
| **Validation** | Output row count equals input FASTA sequence count. |
| **Errors** | Refuses missing reference DBs or pre-existing output dir; exits non-zero. |

## 6. `part_4/gtdb/classify_gtdb.py`
| Item | Contract |
|---|---|
| **Purpose** | Classifies representative sequences against GTDB r232 16S SSU using BLAST+ (`makeblastdb` / `blastn`) with configurable identity and coverage cutoffs. |
| **Inputs** | Representative FASTA (`--fasta`), GTDB r232 `.fna.gz` & `.tsv.gz` archives (`--gtdb-dir`), optional `--id-map`. |
| **Parameters** | `--fasta`, `--out`, `--blast-out`, `--gtdb-dir`, `--id-map`, `--species-id` (`98.7`), `--genus-id` (`94.5`), `--min-cov` (`80`), `--threads`, `--force-blast`. |
| **Outputs** | GTDB taxonomy TSV (`--out`), raw BLAST tabular output (`--blast-out`). |
| **Dependencies** | Python 3.10+, `pandas`, NCBI BLAST+ (`makeblastdb`, `blastn`). |
| **Execution** | `python part_4/gtdb/classify_gtdb.py --fasta input.fasta --out out_gtdb.tsv --gtdb-dir part_4/gtdb --threads 4` |
| **Validation** | Prints summary JSON with `total_features`, `blast_matched`, `classified_genus`, `classified_species`. |
| **Errors** | Fails loudly if BLAST+ binaries or GTDB archives are missing. |

## 7. `part_3/ancombc2/run_ancombc2.R`
| Item | Contract |
|---|---|
| **Purpose** | Runs ANCOM-BC2 bias-corrected differential abundance analysis with sensitivity filtering (`passed_ss`) for binary (`Control`/`IBD`) or 3-group designs. |
| **Inputs** | Feature count table (`--counts`, TSV/CSV), sample metadata (`--metadata`, CSV with `sample_id,group,age_years,sex[,center]`). |
| **Parameters** | `--counts`, `--metadata`, `--out`, `--analysis` (`adjusted`/`adjusted_center`/`unadjusted_complete`/`unadjusted_all`), `--prevalence` (`0.10`), `--p-adjust` (`holm`/`BH`). |
| **Outputs** | `ancombc2_main_results.csv`, `ancombc2_result.rds`, `prevalence_audit.csv`, `run_info.txt`, `sessionInfo.txt`. |
| **Dependencies** | R 4.3+, `ANCOMBC` (2.4+), `phyloseq`/`TreeSummarizedExperiment`. |
| **Execution** | `Rscript part_3/ancombc2/run_ancombc2.R --counts counts.tsv --metadata meta.csv --out out_dir --analysis adjusted_center --prevalence 0.10 --p-adjust BH` |
| **Validation** | `ancombc2_main_results.csv` written with `lfc_`, `q_`, `diff_`, and `passed_ss_` columns. |
| **Errors** | Refuses existing output dir, missing required metadata columns, or <3 remaining samples. |

## 8. `scripts/score_mock12_taxonomy_accuracy.py`
| Item | Contract |
|---|---|
| **Purpose** | Evaluates all 6 full-depth Mock-12 runs × SILVA v138.2 & GTDB r232 against `mock data/source/taxonomy.tsv` (strict + synonym-aware genus precision, recall, F1, read-weighted accuracy). |
| **Inputs** | `results/taxonomy/mock_12/*_{SILVA,GTDB}.tsv`, `results/mock_12/*/counts.tsv`, `mock data/source/taxonomy.tsv`. |
| **Parameters** | None (default repo-relative paths). |
| **Outputs** | `results/comparisons/mock12_taxonomy_accuracy.csv`, `results/figures/benchmark/bench_03_mock12_taxonomy_accuracy.png`. |
| **Dependencies** | Python 3.10+, `pandas`, `numpy`, `matplotlib`, `seaborn`. |
| **Execution** | `python scripts/score_mock12_taxonomy_accuracy.py` |
| **Validation** | Produces 12 rows in `mock12_taxonomy_accuracy.csv` and renders 3-panel PNG. |
| **Errors** | Raises `ValueError` if `Genus` column missing or `FileNotFoundError` if any taxonomy TSV is absent. |

## 9. `scripts/generate_final_da_and_benchmark_plots.py`
| Item | Contract |
|---|---|
| **Purpose** | Generates all 8 Differential Abundance figures (`da_01`–`da_08`) and 2 benchmark figures (`bench_01`–`bench_02`), plus `mock12_full_depth_recovery.csv` and `da_concordance_summary.csv`. |
| **Inputs** | `docs/da_results_windows/`, `docs/da_results_adjusted/`, `docs/mock_subsample/recovery_summary.csv`, `results/standardized_inputs/`, `results/mock_12/`. |
| **Parameters** | None (default repo-relative paths). |
| **Outputs** | `results/figures/da/da_01…da_08.png`, `results/figures/benchmark/bench_01…bench_02.png`, `results/comparisons/mock12_full_depth_recovery.csv`, `results/comparisons/da_concordance_summary.csv`. |
| **Dependencies** | Python 3.10+, `pandas`, `numpy`, `matplotlib`, `seaborn`, `vsearch` (for Mock-12 alignment). |
| **Execution** | `python scripts/generate_final_da_and_benchmark_plots.py` |
| **Validation** | All 10 PNGs written at 220 DPI and non-empty. |
| **Errors** | Exits non-zero on missing required CSVs or column mismatches. |

## 10. `scripts/build_final_reports.py` & `scripts/build_final_pdf_report.py`
| Item | Contract |
|---|---|
| **Purpose** | Updates `docs/compatibility-registry.csv` (48 rows) & `docs/DA_REPORT.md`, and compiles `docs/FINAL_PIPELINE_REPORT.{md,html,pdf}` with all embedded figures and tables. |
| **Inputs** | Verified CSVs in `docs/` & `results/comparisons/` and 11 PNGs in `results/figures/`. |
| **Parameters** | None (default repo-relative paths). |
| **Outputs** | `docs/compatibility-registry.csv`, `docs/DA_REPORT.md`, `docs/FINAL_PIPELINE_REPORT.md`, `docs/FINAL_PIPELINE_REPORT.html`, `docs/FINAL_PIPELINE_REPORT.pdf`. |
| **Dependencies** | Python 3.10+, `pandas`; Google Chrome / Chromium for HTML→PDF print rendering. |
| **Execution** | `python scripts/build_final_reports.py && python scripts/build_final_pdf_report.py` |
| **Validation** | Non-empty `.md`, `.html`, and `.pdf` outputs generated with all 11 figures embedded. |
| **Errors** | Fails loudly if required input CSVs, PNGs, or Chrome executable are missing. |
