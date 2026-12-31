# MicroBioPilot-16S — Stage 2 GUI & Stage 3 Autonomous Agent Report

**Architecture Reference:** *MicroBioAgent: Closed-Loop Planning and Asynchronous Execution for Autonomous Microbiome Analysis* (Zeming Li, Jingjing Wang, Chonghao Wang, Yi Ding, and Lu Zhang — Hong Kong Baptist University, *bioRxiv* `10.64898/2026.11.17.767465v1`).  
**Scope:** Strictly **16S rRNA amplicon analysis** (QC → DADA2 / Mothur / UNOISE3 / Deblur → SILVA v138.2 & GTDB r232 → Mock-12 Calibration / PERMANOVA Confounding → 6-Method DA Multiverse → Synthesis & Reporting).

---

## 1. Stage 3 — 6-Module Closed-Loop 16S Agent (`agent/`)

| Module | File | Role (MicroBioAgent Mapping) |
|---|---|---|
| **1. Local Dataset Inspector & Guardrail Gate** | `agent/inspector.py` | Samples FASTQ lengths/Phred tails/primers locally (`<= 300` reads), validates all 6 integrity & stratification guardrails (`cohort_70`, `pilot_24`, `mock_12`, `unfiltered_178`, or custom user manifests), and emits only a `< 1 KB` aggregate `DatasetProfile`. |
| **2. Live 16S Environment Probe** | `agent/env_probe.py` | Dynamically resolves `Rscript`, `vsearch`, `blastn`, `makeblastdb`, `mothur`, `deblur`, all 9 R packages (`dada2`, `ALDEx2`, `ANCOMBC`, `Maaslin2`, `LinDA`, `DESeq2`, `lefser`, `vegan`, `Biostrings`), and `SILVA v138.2` / `GTDB r232` DB readiness. |
| **3. Hybrid Free-Tier LLM Adapter** | `agent/llm_client.py` | Zero-SDK stdlib REST adapter: **Google Gemini Free Tier** (`GEMINI_API_KEY` -> `gemini-2.5-flash`) → optional OpenAI/Ollama → **automatic deterministic offline fallback** (zero cost, never crashes offline). |
| **4. Closed-Loop DAG Planner & Safety Validator** | `agent/planner.py` | Generates a 12-stage 16S DAG, enforces hard non-overridable safety guardrails (blocks invalid datasets, forbids disease DA on Mock-12, marks Deblur `NOT_SUPPORTED` on Windows/Mock/Trimmomatic), and supports mid-run observation-driven & human plan revisions. |
| **5. Async Execution Engine & Checkpoint Resume** | `agent/async_runner.py` | Runs real `subprocess.Popen` background jobs (`TEMP=D:\_tmp`, `MM_THREADS=2`), adopts verified `EXISTING_VALID` Stage-1 caches for instant demos, persists atomic JSON state to `results/.agent_state/<run_id>.json`, and executes bounded self-healing retries (max 2). |
| **6. Context Compressor & Scientific Critic** | `agent/critic.py` | Compresses multi-KB CSV/log outputs into compact `StepObservation` JSONs (**79.9% verified token reduction**), diagnoses OOM/Mothur/timeout failures, and triggers mid-run `[CLOSED-LOOP-REVISION]` when PERMANOVA Center/Subtype ratio exceeds `1.2×`. |
| **Unified Orchestrator & Registry** | `agent/microbio_agent.py`, `agent/registry.json` | Wires all 6 modules into a single CLI + Python API + Hybrid tool-grounded Q&A engine. |

### Privacy & Data Security Guarantee
- **100% local bioinformatics execution:** Raw FASTQ reads, participant IDs, and sample-level clinical rows **never** leave the local machine.
- When an optional Gemini/OpenAI key is placed in `.env` (gitignored; see `.env.example`), the LLM receives only compact `< 1 KB` aggregate `DatasetProfile` JSONs, compressed `StepObservation` summaries, and aggregate numerical evidence packets.

---

## 2. Stage 2 — Interactive 16S Multiverse GUI (`app/streamlit_app.py`)

Six interactive pages with a custom bio-luminescent Petri-dish theme:
1. **🧬 Overview & Pipeline Map** — Live local 16S tool/DB readiness table, live `DatasetProfile` + Guardrail Gate card (`cohort_70`, `mock_12`, `pilot_24`, `unfiltered_178`), live 12-step Adaptive DAG Plan preview, and Master Scorecard.
2. **🤖 Autonomous Agent Console** — Natural-language 16S goal planner, one-click Async Closed-Loop Runner (cached or fresh subprocess mode), Mid-Run Human Plan Revision controls, Persistent Checkpoint Resume (`results/.agent_state/`), Token Compression metrics, Scientific Critic findings, and Grounded Hybrid Chat (with optional session-only Gemini API key input).
3. **🧫 Cohort-70 Multiverse Lab** — PERMANOVA Center vs Subtype table, CLR-PCA, Top-25 Genera Heatmap, Alpha Diversity, and Bray-Curtis Concordance.
4. **🔬 Mock-12 Ground-Truth Lab** — Full-depth 3×2 recovery table (`99.91%–99.985%` exact reads), 12/12 SILVA vs GTDB taxonomy accuracy (`DADA2 Fixed 230/180` balanced winner `F1 = 0.818` vs `Trimmomatic` `1.000` precision / `5/11` recall trade-off), and genus confusion matrices.
5. **📊 DA Multiverse (48/48)** — Filterable 48-combination summary table across denoisers, taxonomy DBs, and all 6 DA methods + DA diagnostic figures.
6. **📄 Reports & Downloads** — One-click downloads for `MicrobiomePilot_Full_Project_Report.pdf` (20 pages), `FINAL_PIPELINE_REPORT.pdf` (18 pages), `FINAL_PIPELINE_REPORT.html`, `AGENT_AND_GUI_WORKFLOW_REPORT.md`, `FINAL_PROJECT_AUDIT.md`, `SCRIPT_IO_CONTRACTS.md`, and `compatibility-registry.csv`.

---

## 3. Verified 3-Tier Evaluation Results (`tests/test_agent_3tier.py`)

| Tier | Scenario | Key Assertions Verified | Status |
|---|---|---|---|
| **Tier 1** | `mock_12` (`Extreme.1`, `trimmomatic_paired`) | Detects `is_mock=True`, forces `da_multiverse=SKIPPED` (even refusing manual override), enables Mothur `split.abund(cutoff=1)`, marks Deblur `NOT_SUPPORTED`, and verifies Precision-vs-Recall Critic (`0.818` F1 vs `1.000` precision). | **PASS** |
| **Tier 2** | `cohort_70` & `pilot_24` | Executes closed-loop DAG; `community_confounding` PERMANOVA (`1.49×–1.65×`, $p = 0.005$) automatically fires `[CLOSED-LOOP-REVISION]` (`ENABLE_CENTER_ADJUSTED_MODELS`) on pending `da_multiverse`; achieves **79.9% context token compression** (`5,702 → 1,146` tokens); passes 5/5 grounded Q&A checks. | **PASS** |
| **Tier 3** | `unfiltered_178`, custom bad manifest, checkpoint resume, self-healing | Blocks `unfiltered_178` & missing-FASTQ custom manifests (`BLOCKED_BY_GUARDRAIL`); pauses at step 4, applies human revision, and resumes cleanly from `results/.agent_state/<run_id>.json`; verifies bounded (max 2 retries) OOM/Mothur/timeout diagnosis. | **PASS** |
| **Guardrails** | `tests/test_input_guardrails.py` | 6/6 automated safety tests (`valid_baseline`, duplicate IDs, repeated subjects, missing FASTQs, metadata mismatch, mock disease-DA prohibition). | **PASS (6/6)** |

---

## 4. Exact Launch Commands (Windows / Linux / macOS)

```powershell
# 1. Optional: enable free-tier Google Gemini LLM reasoning (works 100% offline without this!)
Copy-Item .env.example .env
# Edit .env and paste your free key from https://aistudio.google.com/apikey into GEMINI_API_KEY=

# 2. Probe local 16S tools, R packages, and SILVA/GTDB databases
python -m agent.microbio_agent --probe

# 3. Run the full closed-loop 16S demo (Inspect -> Plan -> Async -> PERMANOVA Auto-Revision -> Critic)
python -m agent.microbio_agent --demo

# 4. Ask a grounded 16S scientific question
python -m agent.microbio_agent --ask "Why did center adjustment change ANCOM-BC2?"

# 5. Run the 3-tier verification & 6/6 input guardrail suites
python tests/test_agent_3tier.py
python tests/test_input_guardrails.py

# 6. Launch the interactive Streamlit GUI
pip install -r app/requirements_gui.txt
streamlit run app/streamlit_app.py
```
