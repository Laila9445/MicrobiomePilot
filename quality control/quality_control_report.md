# Quality Control, Paired-End Trimming & IBDMDB Benchmark Report — Full 70-Patient IBD Cohort

> [!IMPORTANT]
> **Executive Summary (Full 70-Patient Cohort = 140 Paired-End Files):** All **70 independent patients** (`32 Crohn's Disease [CD]`, `18 Ulcerative Colitis [UC]` = **`50 IBD`** vs. **`20 nonIBD Controls`**; **140 paired-end 16S V4 `.fastq.gz` files**, **`2,861,410` raw read pairs / `5,722,820` total raw reads**) passed all **9 Stage 0 & Stage 1 pre-flight validation checkboxes (`C01`–`C09`)**.
> - **Before vs. After Trimming (`truncLen = 230 bp R1 / 180 bp R2`, `truncQ = 2`, `maxN = 0`, `maxEE = 2.0 / 2.0`):** Retained **`90.00%` (`2,575,317` clean synchronized pairs)** uniformly across clinical groups (`89.93% CD`, `89.38% UC`, `89.75% nonIBD`), rescued `Per-Base Sequence Quality` from **`140 / 140 FAIL` → `0 / 140 FAIL` (`139 PASS + 1 mild WARN`)**, reduced max 3' adapter read-through from **`49.11%` (`22` failed/warned files) → `0.23%` (`140 / 140 PASS`)**, removed `100%` of ambiguous `N` bases, and preserved **`157 bp`** of clean V4 overlap. Both all 70 trimmed patient pairs and `mock-12` (`Extreme.1`, `1,340,061` clean pairs) are stored together in `quality control/trimmed_fastq/` (`71` folders = `142` `.fastq.gz` files).
> - **Head-to-Head Benchmark Against IBDMDB's Official Pre-Cleaned Portal Across All 70 Identical Patients (`70 / 70` Matched Biopsies):** Read counts correlate at **Pearson $r = 0.9953$**, while our paired-end pre-truncation **outperformed IBDMDB's portal pipeline (`90.00%` [`2,575,317`] vs. `85.79%` [`2,454,663`] — `+120,654` clean reads rescued)** and rescued **10 patients (`+21` to `+78` percentage points)** where untrimmed 3' tail collisions caused IBDMDB's merger to discard `31%–89%` of reads!

---

## 1. Stage 0 & Stage 1 Pre-QC Validation Checkboxes (`9 / 9 PASS` Across All 70 Patients)

| Code | Workbook Ref | Validation Checkbox | Status | Verified Evidence (`01_stage1_validation_checklist.csv`) |
|---|---|---|---|---|
| **`C01`** | `D01` | Assay confirmed as 16S rRNA V4 amplicon | `[x] PASS` | All 70 manifest rows specify `16S V4 (515F-806R)`; SRA `LibraryStrategy = AMPLICON`. |
| **`C02`** | `B04 / D06` | 1-to-1 `sample_id` match between Metadata & Manifest | `[x] PASS` | `70 / 70` `sample_id`s match in exact row order (`0` missing or unmatched IDs). |
| **`C03`** | `B02` | All 70 Forward (`R1`, `_1.fastq.gz`) files present & non-empty | `[x] PASS` | `70 / 70` `R1` files verified inside `data/ibd/fastq/<sample_id>/`. |
| **`C04`** | `B03 / D03` | All 70 Reverse (`R2`, `_2.fastq.gz`) files present (`paired-end`) | `[x] PASS` | `70 / 70` `R2` files verified inside `data/ibd/fastq/<sample_id>/`. |
| **`C05`** | `D04` | Gzip stream & 4-line Phred+33 FASTQ syntax valid | `[x] PASS` | `140 / 140` `.fastq.gz` files decompressed cleanly with valid quality strings. |
| **`C06`** | `D03 / D06` | Paired-end synchronization (`R1 == R2 == SRA spots` & read IDs) | `[x] PASS` | Exact synchronization on all 70 pairs (`2,861,410` raw pairs = `5,722,820` raw reads). |
| **`C07`** | `B05 / D07` | Valid clinical group labels (`Crohns`, `UC`, `Control`) | `[x] PASS` | `32 CD` + `18 UC` (`50 IBD`) vs. `20 nonIBD` controls (`0` invalid labels). |
| **`C08`** | `D08` | Statistical independence (no repeated subjects or mixed sites) | `[x] PASS` | `70` unique `subject_id`s (`1` sample/patient), all `Visit 1`, all `Rectum` biopsies. |
| **`C09`** | `D02 / Stage 1` | 5' PCR primers absent & raw uncleaned noise confirmed | `[x] PASS` | `0` reads carry 5' `515F`/`806R` primers; `21` raw reads contain `N`s; `R2` 3' tail drops to `Q = 2`. |

---

## 2. Part A — Complete MultiQC Cohort Audit: All 12 Control Units Side-by-Side (70 Patients = 140 Files)

### Control Unit 01 — MultiQC General Statistics Table Summary (140 Files)
![MultiQC 01 General Statistics](figures/mqc_01_general_statistics_before_vs_after.png)

- **Audit & Explanation:** Summarizes the four General Statistics columns across all 70 Forward (`R1`, blue) and 70 Reverse (`R2`, red) files. Total read depth shifts cleanly from `2.86M` raw pairs to `2.58M` trimmed pairs (`90.00%` retained) with identical `R1` and `R2` distributions (proving strict paired-end lockstep), read length transitions from `250 bp` to exact `230 bp` (`R1`) and `180 bp` (`R2`), `% GC` holds steady at `~52%–55%`, and `% Duplicates` rises slightly as noisy 3' error tails are stripped away.

---

### Control Unit 02 — MultiQC Sequence Counts (`Unique` vs. `Duplicate` Reads, 140 Files)
![MultiQC 02 Sequence Counts](figures/mqc_02_sequence_counts_before_vs_after.png)

- **Audit & Explanation:** Displays total sequencing depth across all 140 files (`5,722,820` raw single reads on the left vs. `5,150,634` trimmed reads on the right). Zero patients drop out after trimming, every `_1`/`_2` mate remains equal in count, and the dark-blue `Unique Reads` fraction shrinks slightly after trimming because fake singletons caused by random 3' basecall errors collapse back into true biological amplicon copies.

---

### Control Unit 03 — MultiQC Sequence Quality Histograms (Per-Base Mean Phred Score, 140 Files)
![MultiQC 03 Per-Base Sequence Quality](figures/mqc_03_per_base_quality_before_vs_after.png)

- **Audit & Explanation:**
  - **Left (`BEFORE`, `140 / 140 FAIL`):** Reverse reads (`R2`, red) decay past the `180 bp` red dashed line into the red `Q < 20` zone (collapsing to `Q = 2` at cycles `220–250`), while Forward reads (`R1`, blue) remain above `Q32` until `230 bp` before crashing abruptly at cycles `242–250` due to run-off past shorter V4 inserts.
  - **Right (`AFTER`, `0 / 140 FAIL`):** Truncating at `R1 = 230 bp` and `R2 = 180 bp` keeps every single patient curve inside the green `Q > 30` zone while preserving $230 + 180 - 253 = \mathbf{157\text{ bp}}$ of clean overlap (`~8×` above `DADA2`'s `20 bp` minimum).

---

### Control Unit 04 — MultiQC Per-Sequence Quality Scores (140 Files)
![MultiQC 04 Per-Sequence Quality Scores](figures/mqc_04_per_sequence_quality_before_vs_after.png)

- **Audit & Explanation:** Enforcing `maxEE = (2.0, 2.0)` and `truncQ = 2` removes the entire low-quality left tail (`Q8–Q28` visible on the left) across all 140 files, concentrating `100%` of retained sequences into a sharp high-accuracy peak at **`Q36–Q38`** (`140 / 140 PASS`).

---

### Control Unit 05 — MultiQC Per-Base Sequence Content (`%A`, `%T`, `%C`, `%G`, 140 Files)
![MultiQC 05 Per-Base Sequence Content](figures/mqc_05_per_base_sequence_content_before_vs_after.png)

- **Audit & Explanation:** Strong position-specific nucleotide waves appear both Before and After because **all 16S V4 amplicons initiate at the exact same conserved bacterial rRNA motif** (`R1` begins `T-A-C-G-T-A-G...`; `R2` begins `C-C-T-G-T-T-T...`). Truncation (right) cleanly removes the terminal `235–250 bp` base-ratio distortion caused by 3' adapter read-through.

---

### Control Unit 06 — MultiQC Per-Sequence GC Content (140 Files)
![MultiQC 06 Per-Sequence GC Content](figures/mqc_06_per_sequence_gc_before_vs_after.png)

- **Audit & Explanation:** Multi-peak `%GC` distributions (`50%–57% GC`) reflect genuine mucosal taxonomic composition across major human gut phyla (*Bacteroidota*, *Firmicutes/Bacillota*, *Proteobacteria/Pseudomonadota*, *Actinobacteriota*) rather than contamination, and remain conserved after trimming with zero extreme-GC artifact peaks.

---

### Control Unit 07 — MultiQC Per-Base `N` Content (140 Files)
![MultiQC 07 Per-Base N Content](figures/mqc_07_per_base_n_content_before_vs_after.png)

- **Audit & Explanation:** Discrete raw ambiguous `N` spikes across `21` raw reads (**Left**) are completely eliminated (`0.000%` flat across all 140 files, **Right**) via `maxN = 0`, satisfying `DADA2`'s strict zero-`N` requirement (`140 / 140 PASS`).

---

### Control Unit 08 — MultiQC Sequence Length Distribution (140 Files)
![MultiQC 08 Sequence Length Distribution](figures/mqc_08_sequence_length_distribution_before_vs_after.png)

- **Audit & Explanation:** All `2.86M` raw pairs at `250 bp` (**Left**) transition to exact uniform lengths of **`230 bp` (`R1`, `2.58M` reads)** and **`180 bp` (`R2`, `2.58M` reads)** (**Right**, `140 / 140 PASS`), ensuring uniform ASV boundary definition in `DADA2`.

---

### Control Unit 09 — MultiQC Sequence Duplication Levels (140 Files)
![MultiQC 09 Sequence Duplication Levels](figures/mqc_09_sequence_duplication_levels_before_vs_after.png)

- **Audit & Explanation:** High copy duplication (`>1k` to `>10k+`) is the expected biological abundance signal of dominant mucosal bacteria (reads must **never** be deduplicated in 16S QC). Notice the `1×` singleton bump at the far left drops lower after trimming (**Right**), proving 3' trimming prevents sequencing errors from fracturing identical bacterial 16S molecules into false singletons.

---

### Control Unit 10 — MultiQC Overrepresented Sequences (140 Files)
![MultiQC 10 Overrepresented Sequences](figures/mqc_10_overrepresented_sequences_before_vs_after.png)

- **Audit & Explanation:** Dominant mucosal 16S V4 variants (*Bacteroides*, *Faecalibacterium*, *Escherichia-Shigella*) naturally account for `60%–95%` of targeted amplicon libraries—especially in inflamed IBD mucosa—and maintain stable relative proportions before vs. after trimming without primer-dimer or PhiX contamination.

---

### Control Unit 11 — MultiQC Adapter Content (140 Files)
![MultiQC 11 Adapter Content](figures/mqc_11_adapter_content_before_vs_after.png)

- **Audit & Explanation:**
  - **Left (`BEFORE`):** Past `230 bp`, shorter V4 inserts read into the 3' sequencing adapter across **22 files (`11 FAIL + 11 WARN`)**, spiking up to **`49.11%`**.
  - **Right (`AFTER`):** Truncating at `230 / 180 bp` + `truncQ = 2` + `maxEE <= 2.0` drops max residual adapter from **`49.11%` → `0.23%`** (**`140 / 140 PASS`**).

---

### Control Unit 12 — MultiQC FastQC Status Check Heatmap (All 140 Paired-End Files × 10 Modules)
![MultiQC 12 Status Heatmap](figures/mqc_12_status_checks_heatmap_before_vs_after.png)

- **Audit & Explanation:** Across all 140 files, the solid red `Per-Base Qual` wall (`140 / 140 FAIL`) and 22 `Adapter Content` warnings/failures on the **Left** turn **solid green** on the **Right** (`139 / 140 PASS + 1 mild WARN` on `Per-Base Qual`; `140 / 140 PASS` across all other 5 technical checks), while the 4 asterisked 16S-biology columns (`Base Content*`, `GC Content*`, `Duplication*`, `Overrep Seqs*`) remain red as expected for targeted amplicon libraries.

---

## 3. Part B — Single-Patient Native FastQC Deep-Dive (1 Sample from 1 Patient: `C3001CSC1`, Reverse Read `R2`)

To inspect full nucleotide-level quartile boxplots in native **FastQC v0.12.1**, we audit **one single biopsy sample from one patient**: **`Patient C3001` (`sample_id = C3001CSC1`, Crohn's Disease, `SRR6704338_2` Reverse Read `R2`; `22,394` raw reads → `20,532` clean reads [`91.69%` kept])**.

### FastQC Graph 01 — Per-Base Sequence Quality (`C3001CSC1` `R2`)
![FastQC 01 Per-Base Quality](figures/fqc_01_C3001CSC1_R2_per_base_quality.png)
- **Audit:** Raw yellow interquartile boxes collapse into the red zone down to `Q = 2` across bases `185–250` (`[FAIL]`, Left); after `180 bp` truncation + `maxEE <= 2`, every yellow box and red median bar sits cleanly inside the green `Q >= 28` zone (`[PASS]`, Right).

### FastQC Graph 02 — Per-Sequence Quality Scores (`C3001CSC1` `R2`)
![FastQC 02 Per-Sequence Quality](figures/fqc_02_C3001CSC1_R2_per_sequence_quality.png)
- **Audit:** Excises the `Q14–Q29` low-quality left shoulder (Left), sharpening the modal read quality peak to **`Q37`** (`>99.98%` base accuracy, Right).

### FastQC Graph 03 — Per-Base Sequence Content (`C3001CSC1` `R2`)
![FastQC 03 Per-Base Sequence Content](figures/fqc_03_C3001CSC1_R2_per_base_sequence_content.png)
- **Audit:** Preserves the crisp conserved 16S V4 3' rRNA nucleotide motif across `1–180 bp` while removing the noisy `181–250 bp` error/run-off region.

### FastQC Graph 04 — Per-Sequence GC Content (`C3001CSC1` `R2`)
![FastQC 04 Per-Sequence GC Content](figures/fqc_04_C3001CSC1_R2_per_sequence_gc_content.png)
- **Audit:** Narrow `51%–55% GC` peak reflects dominant Crohn's mucosal bacterial taxa against FastQC's theoretical whole-genome Gaussian curve.

### FastQC Graph 05 — Per-Base `N` Content (`C3001CSC1` `R2`)
![FastQC 05 Per-Base N Content](figures/fqc_05_C3001CSC1_R2_per_base_n_content.png)
- **Audit:** Removes the raw `N`-containing read (`1 → 0` `N` bases), maintaining `0.0000%` across all 180 bases (`[PASS]`).

### FastQC Graph 06 — Sequence Length Distribution (`C3001CSC1` `R2`)
![FastQC 06 Sequence Length Distribution](figures/fqc_06_C3001CSC1_R2_sequence_length_distribution.png)
- **Audit:** Clean transition from `250 bp` raw reads (`22,394`) to exact uniform `180 bp` trimmed reads (`20,532`, `[PASS]`).

### FastQC Graph 07 — Sequence Duplication Levels (`C3001CSC1` `R2`)
![FastQC 07 Sequence Duplication Levels](figures/fqc_07_C3001CSC1_R2_duplication_levels.png)
- **Audit:** Deduplicated remainder drops from `17.55%` (Left) to `8.43%` (Right) as trimming noisy `181–250 bp` error tails collapses fake 1-bp error singletons back into true high-copy biological 16S variants.

### FastQC Graph 08 — Adapter Content (`C3001CSC1` `R2`)
![FastQC 08 Adapter Content](figures/fqc_08_C3001CSC1_R2_adapter_content.png)
- **Audit:** Eliminates the `>5%` terminal 3' run-off trace at bases `230–250` (`[WARN]`, Left), yielding a flat `0.00%` line across `1–180 bp` (`[PASS]`, Right).

---

## 4. Part C — Head-to-Head Benchmark Against IBDMDB's Official Pre-Cleaned Portal Across ALL 70 Identical Patients

All **70 / 70** of our patients have pre-processed `.fastq.gz` files hosted on `ibdmdb.org` (`multiqc_ibdmdb_portal.html`, `03_our_trimmed_vs_ibdmdb_portal.csv`). Comparing **OUR After-Trimming Paired-End QC (`140` paired files)** against **IBDMDB's Official Pre-Cleaned/Merged Portal (`70` files)** across the **exact same 70 biopsies** establishes three major findings:

1. **Cohort-Wide Benchmark Agreement ($r = 0.9953$):** Across all `2,861,410` raw SRA pairs, our paired-end trimming retained **`2,575,317` clean pairs (`90.00%`)** vs. **`2,454,663` merged reads (`85.79%`)** on IBDMDB's official portal (**`+120,654` clean reads rescued**; matching within `~1%` on 55 of 70 patients).
2. **10 Patients Rescued (`+21` to `+78` Percentage Points!):** Whenever a biopsy had 3' `Q = 2` / adapter read-through at cycles `232–250`, IBDMDB's portal pipeline tried to merge untrimmed `250 bp` reads directly—causing tail-collision mismatches that wiped out **`31%–89%`** of reads (`5` patients collapsed below `2,000` reads on IBDMDB's portal, risking clinical sample dropout!). Cutting the noisy 3' tails first at `(230, 180)` rescued all 10 patients to **`86.8%–91.7%`** clean retention:

| Rescued Patient (`sample_id`) | Disease Group | Raw SRA Pairs | **IBDMDB Portal Kept (`%`)** | **OUR Trimmed Kept (`%`)** | **Gain (`+pct pts`)** |
|---|---|---|---|---|---|
| **`P6024CSC1`** | `CD` | `11,944` | `1,366 (11.44%)` | **`10,639 (89.07%)`** | **`+77.63%`** (`7.8×` more reads) |
| **`H4039CSC1`** | `CD` | `8,597` | `1,132 (13.17%)` | **`7,703 (89.60%)`** | **`+76.43%`** (`6.8×` more reads) |
| **`M2039CSC1`** | `nonIBD` | `7,999` | `1,036 (12.95%)` | **`7,087 (88.60%)`** | **`+75.65%`** (`6.8×` more reads) |
| **`C3035CSC2`** | `CD` | `5,737` | `853 (14.87%)` | **`4,978 (86.77%)`** | **`+71.90%`** (`5.8×` more reads) |
| **`H4001CSC1`** | `CD` | `9,697` | `1,987 (20.49%)` | **`8,513 (87.79%)`** | **`+67.30%`** (`4.3×` more reads) |
| **`C3001CSC1`** | `CD` | `22,394` | `12,124 (54.14%)` | **`20,532 (91.69%)`** | **`+37.55%`** |
| **`H4006CSC2`** | `CD` | `26,546` | `14,842 (55.91%)` | **`23,551 (88.72%)`** | **`+32.81%`** |
| **`C3032CSC1`** | `UC` | `21,148` | `11,767 (55.64%)` | **`18,642 (88.15%)`** | **`+32.51%`** |
| **`C3034CSC2`** | `UC` | `28,107` | `17,287 (61.50%)` | **`25,235 (89.78%)`** | **`+28.28%`** |
| **`M2014CSC1`** | `CD` | `16,544` | `11,465 (69.30%)` | **`15,006 (90.70%)`** | **`+21.40%`** |

3. **True Paired-End Phred Integrity vs. Variable Merged Artifacts (`70 / 70 WARN`):** IBDMDB's portal files are pre-merged single reads with variable lengths (`194–489 bp`, triggering **`70 / 70 WARN`** on `Sequence Length Distribution` due to `>300 bp` chimeric/off-target tails) and synthetic post-merge Phred scores unsuitable for `DADA2::learnErrors()` + `mergePairs()` or `Mothur::make.contigs()`.

---

### Benchmark Graph 01 — Read Retention & Concordance Across All 70 Identical Patients
![Benchmark 01 Retention Same 70 Patients](figures/cmp_01_read_retention_same_70_patients.png)

### Benchmark Graph 02 — MultiQC Per-Base Quality: OUR Trimmed Paired Reads (140 Files) vs. IBDMDB Portal (70 Files)
![Benchmark 02 MultiQC Per-Base Quality](figures/cmp_02_multiqc_per_base_quality_ours_vs_ibdmdb.png)

### Benchmark Graph 03 — Sequence Length Distribution: Uniform `230 / 180 bp` (`140/140 PASS`) vs. Variable Merged (`70/70 WARN`)
![Benchmark 03 Sequence Length Distribution](figures/cmp_03_multiqc_length_ours_vs_ibdmdb.png)

### Benchmark Graph 04 — MultiQC Status Check Heatmap: OUR After-Trimming (`140` Files) vs. IBDMDB Portal (`70` Files)
![Benchmark 04 MultiQC Status Heatmap](figures/cmp_04_multiqc_status_heatmap_ours_vs_ibdmdb.png)

### Benchmark Graph 05 — Single Patient `C3001` (`C3001CSC1`) Native FastQC: OUR Trimmed vs. IBDMDB Portal (`206615`)
![Benchmark 05 Single Patient C3001CSC1](figures/cmp_05_single_patient_C3001CSC1_fastqc_ours_vs_ibdmdb.png)

---

## 5. Final Retention Summary Across All 70 Patients + Mock-12 (`02_trimming_retention_summary.csv`)

| Group | Samples (`n`) | Raw Read Pairs | Kept Clean Pairs | Mean Retention (`%`) | Min–Max Retention (`%`) |
|---|---|---|---|---|---|
| **`CD` (Crohn's Disease)** | `32` | `1,259,901` | `1,134,754` | **`89.93%`** | `86.77% – 92.03%` |
| **`UC` (Ulcerative Colitis)** | `18` | `789,757` | `711,562` | **`89.38%`** | `77.13% – 91.97%` |
| **`nonIBD` (Control)** | `20` | `811,752` | `729,001` | **`89.75%`** | `85.03% – 93.38%` |
| **All 70 Patients Combined** | **`70`** | **`2,861,410`** | **`2,575,317`** | **`90.00%`** | `77.13% – 93.38%` |
| **`Mock-12` (`Extreme.1`)** | `1` | `2,040,485` | `1,340,061` | **`65.67%`** | `1.34M` clean pairs |
