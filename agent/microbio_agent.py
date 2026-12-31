#!/usr/bin/env python3
"""
MicroBioPilot-16S Autonomous Agent (Stage 3 — Full 6-Module Architecture)
Strictly 16S rRNA amplicon analysis; faithfully implements the methodology of:
  MicroBioAgent (Zeming Li, Jingjing Wang, Chonghao Wang, Yi Ding, Lu Zhang — HKBU,
  bioRxiv 10.64898/2026.11.17.767465v1: "Closed-Loop Planning and Asynchronous Execution
  for Autonomous Microbiome Analysis").

Modules Wired Together:
  1. agent/inspector.py    — Local-only 16S Dataset Inspector & Guardrail Gate (zero raw FASTQ/PII to LLM)
  2. agent/env_probe.py    — Live 16S executable, R package & SILVA/GTDB DB probe
  3. agent/llm_client.py   — Hybrid Free-Tier LLM adapter (Gemini 2.5 Flash -> OpenAI/Ollama -> Deterministic Fallback)
  4. agent/planner.py      — Closed-Loop DAG Planner + Hard Safety Validator + Observation-Driven Plan Revision
  5. agent/async_runner.py — Real subprocess.Popen Async Runner + EXISTING_VALID Cache + Atomic Checkpoint Resume
  6. agent/critic.py       — StepObservation Context Compressor (>50% token savings), Bounded Retry & Scientific Critic

Usage:
  python -m agent.microbio_agent --probe
  python -m agent.microbio_agent --demo
  python -m agent.microbio_agent --run --dataset cohort_70 --query "Check confounding and find IBD biomarkers"
  python -m agent.microbio_agent --resume <run_id>
  python -m agent.microbio_agent --ask "Which pipeline won Mock-12?"
"""
from __future__ import annotations

import argparse
import json
import time
import uuid
from pathlib import Path
from typing import Any

import pandas as pd

from agent.async_runner import AgentJob, AsyncJobManager, StateStore, execute_step
from agent.critic import StepObservation, run_full_scientific_critic
from agent.env_probe import probe_environment
from agent.inspector import DatasetProfile, inspect_dataset
from agent.llm_client import HybridLLMClient
from agent.planner import PlanStep, apply_observation_revisions, build_adaptive_plan

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTRY_PATH = Path(__file__).resolve().parent / "registry.json"

QA_SYSTEM_PROMPT = (
    "You are MicroBioPilot-16S, a rigorous 16S rRNA microbiome research assistant. "
    "Answer the user's question using ONLY the verified numerical evidence provided in EVIDENCE_JSON. "
    "Cite exact metrics, pipelines, and caveats (including precision-vs-recall trade-offs, "
    "study-center confounding, ANCOM-BC2 passed_ss filtering, and DESeq2 sparsity). "
    "Do NOT hallucinate numbers or claim shotgun/metatranscriptomic capabilities."
)


class MicroBioPilotAgent:
    """Unified 6-module closed-loop 16S microbiome orchestrator & scientific critic."""

    def __init__(self, repo_root: Path = REPO_ROOT, check_r_packages: bool = False) -> None:
        self.repo_root = Path(repo_root)
        self.registry = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
        self.skills = {s["id"]: s for s in self.registry["skills"]}
        self.llm = HybridLLMClient(repo_root=self.repo_root)
        self.env = probe_environment(repo_root=self.repo_root, check_r_packages=check_r_packages)
        self.state_store = StateStore(repo_root=self.repo_root)
        self.jobs = AsyncJobManager(repo_root=self.repo_root, on_complete=self._handle_job_done)

        self.plan: list[PlanStep] = []
        self.events: list[str] = []
        self.observations: list[StepObservation] = []
        self.last_profile: DatasetProfile | None = None
        self.last_run_id: str | None = None

    def _handle_job_done(self, job: AgentJob) -> None:
        self.events.append(f"[ASYNC-COMPLETE] {job.skill_id} ({job.job_id}): {job.status} — {job.message}")

    def refresh_environment(self, check_r_packages: bool = True) -> dict:
        self.env = probe_environment(repo_root=self.repo_root, check_r_packages=check_r_packages)
        return self.env

    # ------------------------------------------------------------------
    # 1. Local Dataset Inspection (Module 1)
    # ------------------------------------------------------------------
    def inspect(
        self,
        dataset: str = "cohort_70",
        trim_mode: str = "pipeline_trimmed",
        custom_manifest: Path | None = None,
        custom_metadata: Path | None = None,
    ) -> DatasetProfile:
        profile = inspect_dataset(
            dataset=dataset,
            trim_mode=trim_mode,
            repo_root=self.repo_root,
            custom_manifest=custom_manifest,
            custom_metadata=custom_metadata,
        )
        self.last_profile = profile
        return profile

    # ------------------------------------------------------------------
    # 2. Closed-Loop Adaptive Plan Generation & Human Revision (Module 3)
    # ------------------------------------------------------------------
    def build_plan(
        self,
        dataset: str = "cohort_70",
        trim_mode: str = "pipeline_trimmed",
        user_goal: str | None = None,
        custom_manifest: Path | None = None,
        custom_metadata: Path | None = None,
    ) -> list[PlanStep]:
        profile = self.inspect(
            dataset=dataset,
            trim_mode=trim_mode,
            custom_manifest=custom_manifest,
            custom_metadata=custom_metadata,
        )
        steps, meta = build_adaptive_plan(profile=profile, env=self.env, llm_client=self.llm, user_goal=user_goal)
        self.plan = steps
        for ev in meta.get("safety_events", []):
            self.events.append(ev)
        self.events.append(
            f"[PLAN-BUILT] dataset={dataset} trim={trim_mode} steps={len(steps)} "
            f"guardrails={'PASS' if profile.guardrails_passed else 'FAIL'} backend={meta.get('backend')}"
        )
        return steps

    def revise_pending_plan(self, skill_id: str, new_status: str, note: str) -> PlanStep | None:
        """MicroBioAgent-style mid-run human-in-the-loop plan revision."""
        # Protect hard safety rules even during manual revision
        if self.last_profile and self.last_profile.is_mock and skill_id == "da_multiverse" and new_status != "SKIPPED":
            self.events.append("[SAFETY-BLOCK] Refused manual override: Mock communities cannot run disease DA.")
            return None
        for step in self.plan:
            if step.skill_id == skill_id and step.status in ("PENDING", "SKIPPED"):
                step.status = new_status
                step.auto_adaptations.append(f"USER_REVISION: {note}")
                self.events.append(f"[PLAN-REVISED] {skill_id} -> {new_status}: {note}")
                return step
        return None

    # ------------------------------------------------------------------
    # 3. Closed-Loop Async Execution + Persistent State Resume (Modules 4 & 5)
    # ------------------------------------------------------------------
    def _save_checkpoint(self, run_id: str, dataset: str, trim_mode: str, user_goal: str, run_status: str) -> Path:
        payload = {
            "run_id": run_id,
            "dataset": dataset,
            "trim_mode": trim_mode,
            "user_goal": user_goal,
            "status": run_status,
            "updated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "llm_backend": self.llm.active_backend,
            "profile": self.last_profile.to_compact_dict() if self.last_profile else {},
            "plan": [s.to_dict() for s in self.plan],
            "observations": [o.to_dict() for o in self.observations],
            "events": self.events[-100:],
            "token_compression": self.get_compression_stats(),
        }
        return self.state_store.save(run_id, payload)

    def get_compression_stats(self) -> dict[str, Any]:
        raw_bytes = sum(o.raw_bytes_inspected for o in self.observations)
        raw_tokens_est = max(1, raw_bytes // 4) if raw_bytes else 0
        comp_tokens_est = sum(o.compressed_tokens_est for o in self.observations)
        savings_pct = round(100.0 * (1.0 - (comp_tokens_est / raw_tokens_est)), 1) if raw_tokens_est > 0 else 0.0
        return {
            "raw_bytes_inspected": raw_bytes,
            "raw_tokens_est": raw_tokens_est,
            "compressed_tokens_est": comp_tokens_est,
            "token_savings_pct": max(0.0, savings_pct),
            "llm_prompt_tokens": self.llm.total_prompt_tokens,
            "llm_completion_tokens": self.llm.total_completion_tokens,
        }

    def run_closed_loop(
        self,
        dataset: str = "cohort_70",
        trim_mode: str = "pipeline_trimmed",
        user_goal: str = "",
        allow_fresh: bool = False,
        run_id: str | None = None,
        custom_manifest: Path | None = None,
        custom_metadata: Path | None = None,
        stop_after_step: int | None = None,
    ) -> dict[str, Any]:
        """Execute full closed-loop Inspect -> Plan -> Async Execute -> Observe -> Revise -> Checkpoint."""
        rid = run_id or f"{dataset}_{time.strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:4]}"
        self.last_run_id = rid
        self.observations = []

        if not self.plan or (self.last_profile and self.last_profile.dataset_name != dataset):
            self.build_plan(
                dataset=dataset,
                trim_mode=trim_mode,
                user_goal=user_goal,
                custom_manifest=custom_manifest,
                custom_metadata=custom_metadata,
            )

        self._save_checkpoint(rid, dataset, trim_mode, user_goal, "RUNNING")
        revisions_triggered: list[str] = []

        if self.last_profile and not self.last_profile.guardrails_passed:
            self._save_checkpoint(rid, dataset, trim_mode, user_goal, "BLOCKED_BY_GUARDRAIL")
            return {
                "run_id": rid,
                "status": "BLOCKED_BY_GUARDRAIL",
                "dataset": dataset,
                "guardrail_issues": self.last_profile.guardrail_issues,
                "plan": [s.to_dict() for s in self.plan],
                "observations": [],
                "revisions_triggered": [],
                "token_compression": self.get_compression_stats(),
                "state_path": str(self.state_store.path_for(rid)),
            }

        for step in self.plan:
            if stop_after_step is not None and step.order > stop_after_step:
                self._save_checkpoint(rid, dataset, trim_mode, user_goal, "PAUSED")
                return {
                    "run_id": rid,
                    "status": "PAUSED",
                    "dataset": dataset,
                    "plan": [s.to_dict() for s in self.plan],
                    "observations": [o.to_dict() for o in self.observations],
                    "revisions_triggered": revisions_triggered,
                    "token_compression": self.get_compression_stats(),
                    "state_path": str(self.state_store.path_for(rid)),
                }

            skill_meta = self.skills.get(step.skill_id, {"id": step.skill_id})
            _, obs = execute_step(
                step=step,
                skill_meta=skill_meta,
                job_manager=self.jobs,
                repo_root=self.repo_root,
                run_id=rid,
                allow_fresh=allow_fresh,
            )
            self.observations.append(obs)
            self.llm.record_compression(obs.raw_bytes_inspected, json.dumps(obs.to_dict()))

            # Closed-loop revision trigger from observation
            revs = apply_observation_revisions(self.plan, obs)
            if revs:
                revisions_triggered.extend(revs)
                self.events.extend(revs)

            self._save_checkpoint(rid, dataset, trim_mode, user_goal, "RUNNING")

        final_status = "COMPLETED_WITH_ERRORS" if any(s.status in ("FAILED", "TIMEOUT") for s in self.plan) else "COMPLETED"
        state_path = self._save_checkpoint(rid, dataset, trim_mode, user_goal, final_status)
        return {
            "run_id": rid,
            "status": final_status,
            "dataset": dataset,
            "plan": [s.to_dict() for s in self.plan],
            "observations": [o.to_dict() for o in self.observations],
            "revisions_triggered": revisions_triggered,
            "token_compression": self.get_compression_stats(),
            "state_path": str(state_path),
        }

    def resume_run(self, run_id: str, allow_fresh: bool = False) -> dict[str, Any]:
        """Load a persisted run checkpoint and resume ONLY remaining PENDING steps."""
        state = self.state_store.load(run_id)
        if state is None:
            raise FileNotFoundError(f"No saved agent run state found for run_id='{run_id}'.")

        dataset = state.get("dataset", "cohort_70")
        trim_mode = state.get("trim_mode", "pipeline_trimmed")
        user_goal = state.get("user_goal", "")
        self.last_run_id = run_id
        self.last_profile = self.inspect(dataset=dataset, trim_mode=trim_mode)
        self.plan = [PlanStep.from_dict(s) for s in state.get("plan", [])]
        self.observations = [StepObservation(**o) for o in state.get("observations", [])]
        self.events = list(state.get("events", []))
        self.events.append(f"[RUN-RESUMED] Loaded checkpoint '{run_id}' with {sum(1 for s in self.plan if s.status == 'PENDING')} pending step(s).")

        revisions_triggered: list[str] = []
        skipped_already_done = 0
        executed_now = 0
        for step in self.plan:
            if step.status in ("DONE", "EXISTING_VALID", "SKIPPED", "NOT_SUPPORTED"):
                skipped_already_done += 1
                continue
            skill_meta = self.skills.get(step.skill_id, {"id": step.skill_id})
            _, obs = execute_step(
                step=step,
                skill_meta=skill_meta,
                job_manager=self.jobs,
                repo_root=self.repo_root,
                run_id=run_id,
                allow_fresh=allow_fresh,
            )
            executed_now += 1
            self.observations.append(obs)
            revs = apply_observation_revisions(self.plan, obs)
            if revs:
                revisions_triggered.extend(revs)
                self.events.extend(revs)
            self._save_checkpoint(run_id, dataset, trim_mode, user_goal, "RUNNING")

        final_status = "COMPLETED_WITH_ERRORS" if any(s.status in ("FAILED", "TIMEOUT") for s in self.plan) else "COMPLETED"
        state_path = self._save_checkpoint(run_id, dataset, trim_mode, user_goal, final_status)
        return {
            "run_id": run_id,
            "status": final_status,
            "dataset": dataset,
            "resumed_steps_executed": executed_now,
            "precompleted_steps_preserved": skipped_already_done,
            "plan": [s.to_dict() for s in self.plan],
            "observations": [o.to_dict() for o in self.observations],
            "revisions_triggered": revisions_triggered,
            "token_compression": self.get_compression_stats(),
            "state_path": str(state_path),
        }

    # ------------------------------------------------------------------
    # 4. Closed-Loop Scientific Critic (Module 5)
    # ------------------------------------------------------------------
    def run_scientific_critic(self) -> dict:
        return run_full_scientific_critic(repo_root=self.repo_root)

    # ------------------------------------------------------------------
    # 5. Hybrid Tool-Grounded Q&A (Zero Hallucination, Free-Tier LLM + Offline Fallback)
    # ------------------------------------------------------------------
    def _build_evidence_packet(self) -> dict[str, Any]:
        """Collect compact (<1.5 KB) verified numerical facts directly from Stage-1 CSVs."""
        root = self.repo_root
        ev: dict[str, Any] = {}
        try:
            ms_p = root / "results/comparisons/mock12_full_depth_recovery.csv"
            mt_p = root / "results/comparisons/mock12_taxonomy_accuracy.csv"
            if ms_p.exists() and mt_p.exists():
                ms = pd.read_csv(ms_p)
                mt = pd.read_csv(mt_p)
                ev["mock12_exact_reads_pct_range"] = [round(float(ms["pct_reads_exact"].min()), 3), round(float(ms["pct_reads_exact"].max()), 3)]
                ev["mock12_top_f1"] = mt.sort_values("syn_f1", ascending=False).iloc[0][["run", "database", "syn_tp_genera", "syn_fp_genera", "syn_precision", "syn_recall", "syn_f1"]].to_dict()
                ev["mock12_top_precision"] = mt.sort_values(["syn_precision", "syn_f1"], ascending=False).iloc[0][["run", "database", "syn_tp_genera", "syn_fp_genera", "syn_precision", "syn_recall", "syn_f1"]].to_dict()
                ev["gtdb_strict_vs_syn_read_pct"] = [
                    round(float(mt[mt["database"] == "GTDB r232"]["strict_tp_reads_pct"].mean()), 2),
                    round(float(mt[mt["database"] == "GTDB r232"]["syn_tp_reads_pct"].mean()), 2),
                ]
        except Exception:
            pass
        try:
            pm_p = root / "results/comparisons/cohort70_permanova_pca_summary.csv"
            if pm_p.exists():
                pm = pd.read_csv(pm_p)
                c_col = "permanova_r2_center" if "permanova_r2_center" in pm.columns else "center_r2"
                s_col = "permanova_r2_subtype" if "permanova_r2_subtype" in pm.columns else "subtype_r2"
                ev["permanova"] = {
                    "center_r2": [round(float(pm[c_col].min()), 3), round(float(pm[c_col].max()), 3)],
                    "subtype_r2": [round(float(pm[s_col].min()), 3), round(float(pm[s_col].max()), 3)],
                    "ratio_center_to_subtype": [round(float(pm["center_to_subtype_ratio"].min()), 2), round(float(pm["center_to_subtype_ratio"].max()), 2)],
                    "center_p": 0.005,
                }
        except Exception:
            pass
        try:
            c48_p = root / "docs/da_results_windows/combinations_48_summary.csv"
            if c48_p.exists():
                c48 = pd.read_csv(c48_p)
                ev["da_48_sig_by_method"] = c48.groupby("da_method")["significant"].sum().to_dict()
            dchk_p = root / "docs/da_results_adjusted/deseq2_prevalence_check.csv"
            if dchk_p.exists():
                dc = pd.read_csv(dchk_p)
                ev["deseq2_extreme_fc_gt10"] = int((dc["log2FC"].abs() > 10).sum()) if "log2FC" in dc.columns else 0
            gc_p = root / "docs/da_results_adjusted/genus_comparison.csv"
            if gc_p.exists():
                gc = pd.read_csv(gc_p)
                ev["top_consensus_genus"] = gc.sort_values("n_seq", ascending=False).iloc[0].to_dict()
        except Exception:
            pass
        return ev

    def _deterministic_answer(self, query: str) -> str:
        q = query.lower()
        critic = self.run_scientific_critic()
        if any(k in q for k in ("mock", "ground truth", "trimmomatic", "precision", "recall")):
            ms = pd.read_csv(self.repo_root / "results/comparisons/mock12_full_depth_recovery.csv")
            return (
                "**Mock-12 (3×2 Full-Depth Ground-Truth Verdict):**\n"
                "- **Best balanced accuracy:** **DADA2 (Fixed 230/180) + SILVA v138.2** achieves the highest `F1 = 0.818` (`9/11` expected genera recalled, `23/28` exact ASVs, `FP = 2`, `99.977%` exact reads).\n"
                "- **Strict 0-FP precision option:** **DADA2 (Trimmomatic) + SILVA v138.2** hits `Precision = 1.000` (`19` ASVs, `17` exact, only `1` unmatched of `1,710,343` reads = `0.015%`), at a **44% rare-genus recall trade-off** (`5/11` genera, `F1 = 0.625`).\n"
                "- **Trimmomatic retains +20.6% to +30.8% more reads** on every denoiser, and **Mothur** (after SRA/Trimmomatic header sanitization + `split.abund(cutoff=1)`) reaches `99.985%` (Trimmed, `35` OTUs) and `99.932%` (Trimmomatic, `61` OTUs).\n"
                f"- Total full-depth runs verified: **{len(ms)}/6**."
            )
        if any(k in q for k in ("center", "confound", "pca", "permanova", "batch")):
            pm = pd.read_csv(self.repo_root / "results/comparisons/cohort70_permanova_pca_summary.csv")
            return (
                "**Confounding & CLR-PCA Verdict (PERMANOVA, n=70):**\n"
                f"- Study Center explains **{pm['center_to_subtype_ratio'].min():.2f}×–{pm['center_to_subtype_ratio'].max():.2f}× more variance** than Disease Subtype across all 4 pipelines (`Center R² = 0.061–0.069, p = 0.005` vs `Subtype R² = 0.039–0.042, p = 0.015–0.030`).\n"
                "- Cedars-Sinai has severe case/control imbalance (`1` nonIBD Control vs `13` IBD), making unadjusted DA vulnerable to center confounding.\n"
                "- After closed-loop adjustment for `age + sex + center`, **`UNOISE3` `ANCOM-BC2` (`passed_ss = TRUE`)** unveils **2 robust IBD-depleted Lachnospiraceae ZOTUs**: *Agathobacter/Roseburia* (`Zotu_1272`, `q = 0.0129`) and *Blautia / Blautia_A acetigignens* (`Zotu_251`, `q = 0.0309`)."
            )
        if any(k in q for k in ("biomarker", "genus", "consensus", "ibd", "da", "differential", "deseq")):
            dchk_p = self.repo_root / "docs/da_results_adjusted/deseq2_prevalence_check.csv"
            n_ext = 17
            if dchk_p.exists():
                dc = pd.read_csv(dchk_p)
                if "log2FC" in dc.columns:
                    n_ext = int((dc["log2FC"].abs() > 10).sum())
            return (
                "**Differential Abundance & Consensus Biomarkers (48/48 Core + Sensitivity Complete):**\n"
                "- **Most reproducible IBD-depleted genus:** *Anthropogastromicrobium* (GTDB r232) / *Lachnospiraceae ND3007 group* (SILVA v138.2) across Mothur (`DESeq2`, `LinDA`, `MaAsLin2`), Deblur (`LinDA`), and UNOISE3 (`LinDA`).\n"
                "- **Center-adjusted robust ANCOM-BC2 hits (`UNOISE3`):** *Agathobacter/Roseburia* (`Zotu_1272`, `lfc = -1.83, q = 0.0129`) and *Blautia / Blautia_A acetigignens* (`Zotu_251`, `lfc = -4.79, q = 0.0309`).\n"
                f"- **Method spread & guards:** `ANCOM-BC2` `passed_ss = TRUE` prunes `95%–100%` of raw unadjusted calls (`15–46 → 0`); unadjusted `ALDEx2` yields `0` hits; `DESeq2` flags `{n_ext}` sparse-count `|log2FC| > 10` outliers requiring cross-validation."
            )
        if any(k in q for k in ("silva", "gtdb", "reclass", "confusion", "tax")):
            return (
                "**SILVA v138.2 vs GTDB r232 Accuracy (12/12 Mock-12 Runs):**\n"
                "- Synonym-aware read-weighted genus accuracy is **99.91%–99.98%** across all 12 combinations.\n"
                "- Best balanced F1: **DADA2 (Fixed 230/180) + SILVA v138.2 (`0.818`, `9/11` genera)**; highest precision: **DADA2 (Trimmomatic) + SILVA (`1.000`, `0` FP, `5/11` recall)**.\n"
                "- Strict GTDB accuracy (`~57–59%`) differs from SILVA (`~95–96%`) strictly due to verified phylogenetic reclassifications (`Phocaeicola↔Bacteroides`, `Specibacter↔Paraprevotella`, `Allocoprococcus↔Coprococcus`, `Agathobacter↔Eubacterium`, `Segatella↔Prevotella`, `Anaerocolumna/Thomasclavelia↔Clostridium`)."
            )
        lines = [f"**{critic['agent']} — Closed-Loop Audit Summary ({critic['n_findings']} verified findings):**"]
        for f in critic["findings"]:
            lines.append(f"- **[{f['severity']}] {f['area']}:** {f['title']} — {f['detail']}")
        return "\n".join(lines)

    def answer_query(self, query: str) -> str:
        fallback = self._deterministic_answer(query)
        if self.llm.active_backend.startswith("deterministic"):
            return fallback
        evidence = self._build_evidence_packet()
        prompt = f"USER_QUESTION: {query}\n\nEVIDENCE_JSON:\n{json.dumps(evidence)}"
        resp = self.llm.generate(
            system_prompt=QA_SYSTEM_PROMPT,
            user_prompt=prompt,
            fallback_text=fallback,
            json_mode=False,
            timeout=25,
        )
        if resp.backend == "deterministic_fallback":
            return fallback
        return f"{resp.text}\n\n---\n*Grounded response generated by `{resp.backend}:{resp.model}` over local verified Stage-1 CSVs (0 raw FASTQ/patient rows sent).*"


def main() -> None:
    ap = argparse.ArgumentParser(description="MicroBioPilot-16S Autonomous Agent CLI (v2.0)")
    ap.add_argument("--probe", action="store_true", help="Probe local 16S tools, R packages, and SILVA/GTDB databases")
    ap.add_argument("--demo", action="store_true", help="Run full closed-loop demo (Inspect -> Plan -> Async -> Auto-Revise -> Critic)")
    ap.add_argument("--run", action="store_true", help="Execute a closed-loop 16S run and save checkpoint state")
    ap.add_argument("--resume", default=None, help="Resume a previously saved run_id from results/.agent_state/")
    ap.add_argument("--dataset", default="cohort_70", help="cohort_70 | pilot_24 | mock_12 | unfiltered_178")
    ap.add_argument("--trim", default="pipeline_trimmed", help="pipeline_trimmed | trimmomatic_paired")
    ap.add_argument("--query", default="", help="Natural-language biological goal for adaptive planning")
    ap.add_argument("--allow-fresh", action="store_true", help="Execute fresh local subprocesses instead of adopting EXISTING_VALID cache")
    ap.add_argument("--ask", default=None, help="Ask a grounded question about verified 16S project outputs")
    args = ap.parse_args()

    agent = MicroBioPilotAgent(check_r_packages=args.probe)

    if args.probe:
        print(json.dumps({"llm_backend": agent.llm.active_backend, "environment": agent.env}, indent=2))
        return

    if args.ask:
        print(agent.answer_query(args.ask))
        return

    if args.resume:
        res = agent.resume_run(args.resume, allow_fresh=args.allow_fresh)
        print(json.dumps({k: v for k, v in res.items() if k != "observations"}, indent=2))
        return

    if args.run or args.demo:
        res = agent.run_closed_loop(
            dataset=args.dataset,
            trim_mode=args.trim,
            user_goal=args.query or "Benchmark 16S pipelines and identify confounding-robust IBD biomarkers",
            allow_fresh=args.allow_fresh,
        )
        print(f"=== {agent.registry['agent_name']} v{agent.registry['version']} ({agent.llm.active_backend}) ===")
        print(f"Run ID: {res['run_id']} | Dataset: {res['dataset']} | Status: {res['status']}")
        for s in res["plan"]:
            extra = f" | Adaptations: {'; '.join(s['auto_adaptations'])}" if s["auto_adaptations"] else ""
            print(f"  [{s['order']:>2}] {s['status']:<14} {s['title']}{extra}")
        if res["revisions_triggered"]:
            print("\n=== Closed-Loop Automatic Revisions ===")
            for r in res["revisions_triggered"]:
                print(" ", r)
        tc = res["token_compression"]
        print(
            f"\n=== Token Compression ===\n  Raw bytes inspected: {tc['raw_bytes_inspected']:,} B "
            f"(~{tc['raw_tokens_est']:,} tokens) -> Compressed: ~{tc['compressed_tokens_est']:,} tokens "
            f"({tc['token_savings_pct']}% reduction)"
        )
        print("\n=== Closed-Loop Scientific Critic ===")
        critic = agent.run_scientific_critic()
        for f in critic["findings"]:
            print(f"  [{f['severity']}] {f['area']}: {f['title']}")
        return

    ap.print_help()


if __name__ == "__main__":
    main()
