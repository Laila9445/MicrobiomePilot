# MicrobiomePilot — Full Detailed Results & Scientific Interpretation Report

**Project Title:** MicrobiomePilot — 16S rRNA Multiverse Benchmarking & Autonomous BioAgent  
**Repository:** https://github.com/Laila9445/MicrobiomePilot (`main`)  
**Team Members:**
- **Nada Mohamed** — `231001170`
- **Laila Mohamed** — `231000678`
- **Hager Hashim** — `231000899`
- **Yousef Eldeep** — `231002054`

**Date:** December 30, 2026  
**Companion Deck:** `docs/MicrobiomePilot_Final_Presentation.pptx` (26 slides, 4.58 MB, fade transitions, all 17 figures)  
**Companion PDF:** `docs/FINAL_PIPELINE_REPORT.pdf` (18 pages, 5.99 MB, all 17 figures)

---

## 1. Introduction & Motivation

16S rRNA amplicon sequencing is one of the most widely used approaches for profiling human gut microbiomes in conditions such as **Inflammatory Bowel Disease (IBD)**. However, a well-known **reproducibility crisis** affects microbiome studies:
1. **Sequence-processing choices** (ASV denoisers vs 97% OTU clustering vs fixed-length ESVs) drastically alter feature counts and read retention.
2. **Taxonomy reference databases** (`SILVA v138.2` vs `GTDB r232`) frequently disagree on genus nomenclature due to phylogenetic splits and reclassifications.
3. **Differential abundance (DA) methods** rely on different normalization, zero-handling, and distributional assumptions — often producing wildly different hit lists on the exact same dataset.
4. **Confounding variables** (especially multi-center batch effects) can overshadow the biological disease signal if left unadjusted.

**MicrobiomePilot** solves this through a **three-stage modular architecture**:
- **Stage 1 — Automated Benchmarking Engine:** Runs **4 sequence processors × 2 taxonomy databases × 6 DA methods = 48 combinations**, anchored by a **Mock-12 ground-truth community**, automated QC routing, input guardrails, and content-addressed caching.
- **Stage 2 — Interactive Bacteria-Themed GUI:** Multi-page local Streamlit web app (`app/streamlit_app.py`) + instant zero-install HTML GUI (`docs/MicrobiomePilot_Agent_GUI.html`).
- **Stage 3 — `MicroBioPilot-16S` Autonomous Agent:** Closed-loop planner, async job queue with mid-run plan revision, rule-based scientific critic, and grounded Q&A (`agent/microbio_agent.py`), inspired by *MicroBioAgent* (Li et al., 2026, HKBU — bioRxiv `10.64898/2026.11.17.767465v1`).

---

## 2. Datasets, Guardrails & QC Routing

### 2.1 Datasets Used
| Dataset | Role | Structure | Verified Status |
|---|---|---|---|
| **`cohort_70`** | Main biological discovery cohort | 70 samples (140 paired FASTQs): **50 IBD** (`32` Crohn's disease + `18` UC) vs **20 Control** across 4 study centers (`Cincinnati`: 27, `MGH`: 19, `Cedars-Sinai`: 14, `MGH Pediatrics`: 10) | **DONE** |
| **`pilot_24`** | Development & debugging subset | 24 samples (rows 1–24 of `cohort_70`): `8 CD / 8 UC / 8 Control`, deduplicated | **DONE** |
| **`mock_12` (`Extreme.1`)** | Ground-truth technical benchmark | 1 deep sample (`2,040,485` raw paired reads), **27 bacterial strains across 11 legacy genera**. **No disease DA permitted.** | **DONE (3×2 matrix)** |
| **`unfiltered_176` / `178`** | Negative guardrail benchmarks | Repeated subjects / missing files / metadata mismatches | **6/6 automated synthetic guardrail tests PASS** |

### 2.2 QC Routing & Mock-12 Trimmomatic Audit
- **Cohort-70:** All 70 trimmed samples routed `PASS_UNCHANGED`; raw reads routed `PROCESS_REQUIRED`.
- **Mock-12 (`Extreme.1`) pipeline trim:** Retained `1,340,061 / 2,040,485` pairs (**`65.67%`**).
- **Mock-12 uploaded Trimmomatic / FastQC / MultiQC audit:** Retained `2,012,642` pairs (**`98.64%`**), **`0` ambiguous N bases**, **`86.41%`** with `≥20 bp` V4 overlap, and **`49.67%`** meeting `230/180 bp`.
- **Critical engineering fixes applied:**
  1. **Mothur `SIGSEGV` fix (`part_3/mothur/run_mothur.py`):** Normalized SRA `.1/.2` suffixes on FASTQ `@` headers AND stripped repeated read IDs on Trimmomatic `+` quality lines.
  2. **Mothur deep single-sample optimization:** Added standard `split.abund(cutoff=1)` before `pre.cluster` to prevent quadratic singleton blowup.
  3. **DADA2 single-sample checkpointing (`part_3/dada2/run_dada2.R`):** Wrapped single-sample error lists and enabled checkpoint resume (`forward/reverse_error_model.rds`).
  4. **ALDEx2 / LEfSe label fixes:** Fixed `UC` / `CD` / `Control` mapping, `sink()` stream connection, and `conds =` parameter.

---

## 3. Area A — Cohort-70 Sequence Processing (`bench_01`)

| Sequence Method | Feature Type | Total Features | Retention (from Trimmed) | Features ≥10% Prev. (DA Tested) |
|---|---|---:|---:|---:|
| **DADA2** | ASV | 3,605 | **90.72%** | 266 |
| **Mothur** | OTU (97%) | 2,772 | 86.09% | 362 |
| **Deblur** | ESV (230 bp) | 1,816 | 60.08% | 321 |
| **UNOISE3** | ZOTU | 1,361 | 88.99% | **607** |

**Interpretation:**
- **DADA2** retains the highest fraction of trimmed reads (**`90.72%`**) while producing the largest total ASV count (`3,605`), reflecting fine single-nucleotide resolution with a long tail of rare features (`266` pass `≥10%` prevalence).
- **UNOISE3** produces the fewest total ZOTUs (`1,361`), yet retains **`607` features passing `≥10%` prevalence** (over **2.2×** DADA2's tested set), meaning UNOISE3 consolidates rare sequence errors into denser core features.
- **Deblur** trims every sequence to a fixed `230 bp`, discarding shorter/non-matching reads and resulting in the lowest read retention (**`60.08%`**).

---

## 4. Area B — Mock-12 Ground-Truth Benchmark (`bench_02`, `bench_03`, `bench_05`)

### 4.1 Complete 3 × 2 Full-Depth Sequence Recovery (`bench_02`)
Aligned against `mock data/source/expected-sequences.fasta` via `vsearch --usearch_global --strand both`:

| Pipeline × Trimming | Features | Exact (100% ID) | Near (97–99.9%) | Unmatched (<97%) | Total Reads | Exact Read Recovery |
|---|---:|---:|---:|---:|---:|---:|
| **DADA2 (Pipeline Trimmed)** | 28 | **23** | 1 | 4 | 1,307,474 | **99.977%** |
| **DADA2 (Trimmomatic)** | **19** | 17 | 1 | **1** | **1,710,343** | **99.958%** |
| **Mothur (Pipeline Trimmed)** | 35 | 21 | 2 | 12 | 1,203,274 | **99.985%** |
| **Mothur (Trimmomatic)** | 61 | **22** | 6 | 33 | 1,548,804 | **99.932%** |
| **UNOISE3 (Pipeline Trimmed)** | 27 | 21 | 1 | 5 | 1,319,701 | **99.977%** |
| **UNOISE3 (Trimmomatic)** | 36 | 21 | 1 | 14 | 1,591,137 | **99.907%** |

**Interpretation:**
- **Every single runnable full-depth pipeline achieves `≥99.91%` exact read recovery.**
- **Trimmomatic retains `+20.6%` to `+30.8%` more reads** across every pipeline (`DADA2`: `+30.8%`, `Mothur`: `+28.7%`, `UNOISE3`: `+20.6%`).
- **`DADA2 (Trimmomatic)` is the precision champion:** only **`1` unmatched ASV (`0.015%` of 1.71M reads)**. In contrast, Trimmomatic introduces more low-abundance unmatched features in **Mothur** (`12 → 33`) and **UNOISE3** (`5 → 14`).
- Removing error singletons in Mothur (`split.abund=1`) cuts spurious OTUs drastically compared to the un-filtered subsampled Mothur run (`528` OTUs, `437` unmatched).
- *Environment limitation:* Fresh **Deblur** execution on Mock-12 is **`NOT_SUPPORTED`** in the active R 4.3 / Python 3.11 environment (requires an isolated legacy Python 3.8 CLI).

### 4.2 Mock-12 Taxonomy Accuracy & Genus Confusion Matrices (`bench_03`, `bench_05`)
All **12 / 12** runs (`6 pipeline×trim × 2 databases`) were scored against `mock data/source/taxonomy.tsv` (`11` expected legacy genera):

- **Read-weighted synonym-aware genus accuracy:** **`99.91% – 99.98%`** across all 12 combinations.
- **Best overall F1 score:** **`DADA2 (Trimmed)` + `SILVA v138.2`** (**F1 = `0.818`**, `TP=9, FN=2, FP=2, TN=37`).
- **Highest precision (zero false positives):** **`DADA2 (Trimmomatic)` + `SILVA v138.2`** (**Precision = `1.000`**, `TP=5, FN=6, FP=0, TN=39`).
- **Why strict GTDB accuracy looks lower (`57.0–59.4%` vs `95.3–95.9%` for SILVA):** GTDB r232 splits several legacy genera into phylogenetically cleaner lineages:
  - `Bacteroides vulgatus` → **`Phocaeicola`**
  - `Paraprevotella clara` → **`Specibacter`**
  - `Coprococcus comes` → **`Allocoprococcus`**
  - `Eubacterium rectale` → **`Agathobacter`**
  - `Prevotella copri` → **`Segatella`**
  - `Clostridium cocleatum / xylanovorans` → **`Thomasclavelia` / `Anaerocolumna`**
  Once these verified synonyms are harmonized, GTDB matches SILVA at **`99.91%–99.98%`** read-weighted accuracy!
- **Consistently detected core genera (`12/12` runs):** *Bacteroides*, *Clostridium*, *Coprococcus*, *Parabacteroides*, and *Roseburia*.

---

## 5. Cohort-70 Community Structure & Diversity (`bench_04`, `bench_06`, `bench_07`, `bench_08`)

### 5.1 CLR-PCA & PERMANOVA Confounding Analysis (`bench_04`)
| Pipeline | Tested Features (≥10%) | Subtype R² (p) | Center R² (p) | Center / Subtype Ratio |
|---|---:|---:|---:|---:|
| **DADA2** | 266 | 0.039 (0.030) | **0.061 (0.005)** | **1.57×** |
| **Mothur** | 362 | 0.042 (0.015) | **0.063 (0.005)** | **1.49×** |
| **Deblur** | 321 | 0.040 (0.030) | **0.062 (0.005)** | **1.57×** |
| **UNOISE3** | 607 | 0.042 (0.015) | **0.069 (0.005)** | **1.65×** |

**Interpretation:** Independently across **every single sequence processor**, **Study Center explains `1.49×–1.65×` more community variance than Disease Subtype** (`p = 0.005`). This proves quantitatively why **unadjusted IBD vs Control models are confounded** and must always be paired with center-adjusted models.

### 5.2 Alpha & Beta Diversity (`bench_07`, `bench_08`)
- **Alpha diversity (`bench_07`):** Observed richness tends lower in **Crohn's Disease (CD)** than in Controls/UC across all 4 pipelines (`Deblur KW p = 0.040`, `DADA2 p = 0.050`, `Mothur p = 0.100`, `UNOISE3 p = 0.139`). Shannon and Simpson indices show consistent directional trends.
- **Beta-diversity concordance (`bench_08`, Bray-Curtis across 2,415 sample pairs):**
  - **DADA2 vs Deblur:** **`r = 0.984`** *(near-identical community geometry)*
  - **Deblur vs UNOISE3:** **`r = 0.968`**
  - **DADA2 vs UNOISE3:** **`r = 0.938`**
  - **DADA2 vs Mothur:** **`r = 0.877`** | **Mothur vs UNOISE3:** **`r = 0.795`**
  - *Takeaway:* All three exact/error-corrected denoisers agree remarkably tightly (`r = 0.94–0.98`); 97% OTU clustering diverges modestly.

### 5.3 Top 25 Genera Relative Abundance Heatmap (`bench_06`)
Ward-clustered row Z-scores (`log₁₀ %` relative abundance) across all 70 samples confirm pronounced inter-individual variation, visible center structure, and recurring IBD-associated shifts (elevated pathobiont genera such as *Fusobacterium*, *Escherichia-Shigella*, *Haemophilus*, alongside patchy depletion of butyrate-producing *Lachnospiraceae*).

---

## 6. Area C — Differential Abundance Multiverse (`da_01` – `da_08`)

### 6.1 Primary 48 / 48 Grid (Pooled IBD 50 vs Control 20, Unadjusted, ≥10% Prev.)
- **`ALDEx2`:** **`0`** significant features across all 4 pipelines (most conservative, CLR-based Monte Carlo).
- **`ANCOM-BC2` (sensitivity-filtered):** **`0`** robust unadjusted hits across all 4 pipelines — contrasted sharply against **`15–46` raw hits** (`DADA2`: 18, `Mothur`: 15, `Deblur`: 27, `UNOISE3`: 46) before sensitivity filtering (`da_01`, `da_08`).
- **`DESeq2`:** `0–12` hits (`Mothur`: 12, `UNOISE3`: 6, `DADA2`: 1, `Deblur`: 0). Diagnostics (`da_07`) reveal several extreme **`|log₂FC| > 10`** hits driven by sparse sample prevalence, which must be treated cautiously as potential artefacts.
- **`LinDA`:** `1` hit each in `Mothur`, `Deblur`, and `UNOISE3`; **`MaAsLin2`:** `1` hit in `Mothur`.
- **`LEfSe` (`da_03`):** `10–21` clades per pipeline × database; **no multiple-testing (FDR) correction**, so treat strictly as exploratory hypothesis generation.

### 6.2 Center-Adjusted & Subtype Sensitivity (`da_05`, `da_08`)
- Adjusting for **`age + sex + center`** dramatically alters raw `ANCOM-BC2`, `DESeq2`, and `MaAsLin2` hit profiles across pooled IBD, CD, and UC.
- **Breakthrough robust hits (`UNOISE3` `ANCOM-BC2`, `IBD_adjusted_center`, commit `2453750`):**
  Once study center is accounted for, **`2` sensitivity-filtered, robust IBD-depleted *Lachnospiraceae* ZOTUs** emerge:
  1. **`Zotu_1272`** — `lfc = -1.831`, `q = 0.0129` → **SILVA:** *Agathobacter* | **GTDB:** *Roseburia*
  2. **`Zotu_251`** — `lfc = -4.790`, `q = 0.0309` → **SILVA:** *Blautia* | **GTDB:** *Blautia_A acetigignens*

### 6.3 Cross-Pipeline Consensus Biomarkers (`da_06`)
- **Most reproducible IBD-depleted signal (unadjusted):** ***Anthropogastromicrobium* (GTDB r232) / *Lachnospiraceae ND3007 group* (SILVA v138.2)** — concordant across **Mothur** (`DESeq2`, `LinDA`, `MaAsLin2`), **Deblur** (`LinDA`), and **UNOISE3** (`LinDA`).
- **IBD-enriched candidates (DESeq2):** *Enterocloster*, *Acidaminococcus*, *Fusobacterium*, and *Citrobacter* appear across multiple pipelines, though sparse-count diagnostics remain essential.

---

## 7. Master Scorecard & Winner Per Stage (`bench_09`)

| Stage | Best Method | Key Justification |
|---|---|---|
| **Sequence Processing** | **`DADA2`** | Best Cohort-70 retention (`90.72%`), highest Mock-12 exact ratio (`82.1%`), only `1` unmatched ASV on Trimmomatic (`0.015%` reads). |
| **Trimming** | **`Trimmomatic` + `DADA2`** | `+30.8%` more reads & drops unmatched ASVs `4 → 1`. |
| **Taxonomy Reference** | **`SILVA v138.2`** (+ **`GTDB r232`** check) | Best legacy F1 (`0.818`) & `1.000` precision on DADA2 Trimmomatic; GTDB provides modernized phylogeny (`99.98%` synonym-aware). |
| **DA (Robust / Conservative)** | **Center-Adjusted `ANCOM-BC2` (ss-filtered)** | Filters noisy unadjusted hits and uncovers 2 robust IBD-depleted *Lachnospiraceae* ZOTUs after removing center bias. |
| **DA (Cross-Pipeline Consensus)** | **`LinDA` + `MaAsLin2`** | Consistently identifies *Anthropogastromicrobium* / *Lachnospiraceae ND3007 group* without extreme sparse fold-change artefacts. |

---

## 8. Stages 2 & 3 — `MicroBioPilot-16S` Autonomous Agent & GUI

- **Skill Registry:** `agent/registry.json` (12 skills, compatibility rules, auto-fixes, privacy policy).
- **Autonomous Agent Engine:** `agent/microbio_agent.py` (closed-loop adaptive planner, `AsyncJobManager` thread queue, mid-run plan revision via `revise_pending_plan()`, rule-based scientific critic over real CSV/JSON outputs, grounded Q&A).
- **Bacteria-Themed Streamlit GUI:** `app/streamlit_app.py` (`py -m streamlit run app\streamlit_app.py`).
- **Instant Zero-Install HTML GUI:** `docs/MicrobiomePilot_Agent_GUI.html` (animated Petri-dish SVG hero, 6 interactive tabs, live simulator).

---

## 9. Honest Limitations & Future Work
1. **Fresh `Deblur` Mock-12:** `NOT_SUPPORTED` in the active R 4.3 / Python 3.11 environment (needs isolated Python 3.8).
2. **2 `UNOISE3` `ANCOM-BC2` subtype center cells:** `CD_adjusted_center` and `UC_adjusted_center` exceeded the 10-minute command timeout on `1,361` features (`IBD_adjusted_center` is complete and merged).
3. **LLM Integration (optional Stage 3 extension):** Current agent Q&A is 100% local & deterministic (zero hallucination, zero API keys). Connecting an optional LLM tool-caller to `agent/registry.json` enables free-form conversational orchestration.
4. **Native Windows check:** `scripts/run_stage1.ps1` and `app/streamlit_app.py` are provided for native Windows execution without Docker/WSL2.

---

## 10. Final Conclusion

By uniting **strict QC guardrails**, **Mock-12 ground-truth calibration across both trims and both databases**, **multi-pipeline diversity & PERMANOVA confounding audits**, a **48-combination differential abundance multiverse**, and a **bacteria-themed closed-loop autonomous Agent GUI**, **MicrobiomePilot** delivers a transparent, reproducible, publication-ready blueprint for modern 16S rRNA microbiome research.
