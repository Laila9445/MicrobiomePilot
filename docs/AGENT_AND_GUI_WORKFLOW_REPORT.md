# MicroBioPilot-16S — Autonomous Agent & Bacteria-Themed GUI Report

**Repository:** https://github.com/Laila9445/MicrobiomePilot  
**Inspiration:** *MicroBioAgent: Closed-Loop Planning and Asynchronous Execution for Autonomous Microbiome Analysis* (Zeming Li, Jingjing Wang, Chonghao Wang, Yi Ding, and Lu Zhang — Hong Kong Baptist University, bioRxiv `10.64898/2026.11.17.767465v1`)

---

## 1. What Was Built (Stages 2 & 3 Complete)

| Component | Path | Purpose |
|---|---|---|
| **Skill Registry (`TOOLS.md` equivalent)** | `agent/registry.json` | Machine-readable catalog of all 12 pipeline skills with compatibility rules, runtime estimates, auto-fixes, and local privacy policy. |
| **Autonomous 16S Agent Engine** | `agent/microbio_agent.py` | Closed-loop planner, `AsyncJobManager` (non-blocking thread queue + completion callbacks), mid-run human plan revision (`revise_pending_plan()`), scientific critic over real disk CSV/JSON outputs, and grounded Q&A. |
| **Bacteria-Themed Streamlit GUI (Stage 2+3)** | `app/streamlit_app.py` + `app/requirements_gui.txt` | Real multi-page local web app with bio-luminescent Petri-dish styling, live adaptive plan preview, Agent chat console, async demo, Cohort-70 lab, Mock-12 lab, 48-combo DA filter, and downloadable PDF/HTML/MD reports. |
| **Interactive Standalone HTML GUI** | `docs/MicrobiomePilot_Agent_GUI.html` *(and artifact)* | Self-contained, responsive, theme-aware web GUI with animated bacteria SVG hero banner, interactive 8-stage DAG inspector, Agent console, async job simulator, Cohort-70 PERMANOVA/Bray-Curtis lab, Mock-12 confusion matrix switcher, and filterable 48-row DA explorer. |

---

## 2. How the Full Closed-Loop Workflow Works (Step by Step)

```text
[1. Input Guardrails] -> [2. QC Routing] -> [3. Adaptive Seq Processing]
         -> [4. Dual Taxonomy (SILVA + GTDB)] -> [5. Mock-12 Calibration]
         -> [6. DA Multiverse (48 + Sensitivity)] -> [7. Synthesis Plots (17)]
         -> [8. Agent Critic + PDF/HTML/MD Reports]
```

1. **Stage 1 — Input Validation & Guardrails (`tests/test_input_guardrails.py`):** Checks duplicate sample IDs, repeated subjects (`unfiltered_176/178` hazard), missing FASTQs, metadata mismatch, and blocks disease DA on Mock-12 (`6/6 PASS`).
2. **Stage 2 — Smart QC Routing (`workflow/qc_manager.py`):** Routes every dataset as `PASS_UNCHANGED` (`70/70` cohort trimmed), `PROCESS_REQUIRED` (raw + Mock-12), `FAIL_QC`, or `REVIEW_REQUIRED`.
3. **Stage 3 — Adaptive Sequence Processing:**
   - **DADA2:** Exact ASVs with checkpoint resume (`forward/reverse_error_model.rds`).
   - **Mothur:** Auto-strips SRA `.1/.2` suffixes on `@` lines and repeated IDs on Trimmomatic `+` lines; automatically applies `split.abund(cutoff=1)` for deep single-sample Mock-12 runs.
   - **UNOISE3:** `vsearch` denoising + `uchime3_denovo` chimera removal.
   - **Deblur:** Adopts validated Cohort-70 table (`EXISTING_VALID`); marks fresh Mock-12 / variable-length Trimmomatic as `NOT_SUPPORTED`.
4. **Stage 4 — Dual Taxonomy Assignment:** Batches sequences into one `assignTaxonomy()` call for **SILVA v138.2** (loads 134 MB DB once) and runs BLAST+ against **GTDB r232** (`98.7%` species / `94.5%` genus, `≥80%` cov.).
5. **Stage 5 — Mock-12 Ground-Truth Calibration:** Aligns all 6 full-depth runs (`3×2` matrix) against `expected-sequences.fasta` (`99.91%–99.985%` exact reads) and scores synonym-aware taxonomy accuracy against `source/taxonomy.tsv` (`99.91%–99.98%` read-weighted genus accuracy) + 2×2 confusion matrices. *(Skips disease DA automatically per Rule 3.C.)*
6. **Stage 6 — Differential Abundance Multiverse (48/48 + Sensitivity):** Executes `ALDEx2`, `ANCOM-BC2`, `DESeq2`, `LinDA`, `MaAsLin2`, and `LEfSe` across both taxonomies + covariate-adjusted (`age+sex`, `age+sex+center`) and subtype (`CD`, `UC`) sensitivity models.
7. **Stage 7 — Synthesis & Visual Benchmarks (17 Figures):** Produces `da_01`–`da_08` and `bench_01`–`bench_09` (CLR-PCA + PERMANOVA, Mock-12 confusion matrices, clustered top-25 genera heatmap, alpha/beta diversity, master scorecard).
8. **Stage 8 — Closed-Loop Scientific Critic & Async Human-in-the-Loop Control:** Reads real outputs to flag key caveats automatically (Center explains `1.49×–1.65×` more variance than Subtype; `UNOISE3` `ANCOM-BC2` center-adjusted yields 2 robust IBD-depleted hits; `DESeq2` extreme `|log2FC|>10` sparse-count warning; GTDB vs SILVA genus splits). Long jobs run asynchronously without blocking the user, and pending steps can be revised mid-run via `revise_pending_plan()`.

---

## 3. How to Run Locally (Linux / Windows Native)

```bash
# 1. Run the Stage 3 Autonomous Agent demo (plan + async job + mid-run revision + critic)
python3 -m agent.microbio_agent --demo

# 2. Ask the Agent a grounded question
python3 -m agent.microbio_agent --ask "Which pipeline won Mock-12?"
python3 -m agent.microbio_agent --ask "Why did center adjustment change ANCOM-BC2?"

# 3. Launch the bacteria-themed Streamlit GUI
pip install -r app/requirements_gui.txt
streamlit run app/streamlit_app.py

# 4. Or open the self-contained HTML GUI directly in any browser (no server needed)
#    docs/MicrobiomePilot_Agent_GUI.html
```
