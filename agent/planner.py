#!/usr/bin/env python3
"""
Module 3: Closed-Loop 16S DAG Planner, Hard Safety Validator & Mid-Run Revision Engine.
Inspired by MicroBioAgent (Li et al., 2026, HKBU — bioRxiv 10.64898/2026.11.17.767465v1).

Architecture:
  1. Builds a scientifically valid baseline 16S DAG from DatasetProfile + EnvironmentProfile.
  2. Optionally uses HybridLLMClient (Gemini free tier / OpenAI / Ollama) to tailor step
     rationales & optional skill toggles to the user's natural-language research goal,
     receiving ONLY the compact (<1 KB) aggregate DatasetProfile + EnvironmentProfile.
  3. Passes EVERY plan through hard deterministic Safety Validation (`validate_plan_safety`):
       - Guardrail failures (repeated subjects, mixed sites, missing FASTQs) BLOCK downstream steps.
       - Mock communities NEVER execute disease-group differential abundance (`da_multiverse=SKIPPED`).
       - Deblur fresh execution is marked `NOT_SUPPORTED` on Windows/Mock/Trimmomatic.
  4. Supports closed-loop mid-run mutation (`apply_observation_revisions`) when upstream
     observations detect scientific signals (e.g., PERMANOVA Center/Subtype > 1.2x -> inject
     age+sex+center adjustment, ANCOM-BC2 `passed_ss=TRUE`, and DESeq2 sparse-count audit).
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from typing import Any

from agent.critic import StepObservation
from agent.inspector import DatasetProfile
from agent.llm_client import HybridLLMClient


@dataclass
class PlanStep:
    order: int
    skill_id: str
    title: str
    status: str = "PENDING"  # PENDING | RUNNING | DONE | EXISTING_VALID | SKIPPED | NOT_SUPPORTED | FAILED | TIMEOUT
    reason: str = ""
    auto_adaptations: list[str] = field(default_factory=list)
    params: dict[str, Any] = field(default_factory=dict)
    depends_on: list[str] = field(default_factory=list)
    cache_ready: bool = False

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "PlanStep":
        return cls(
            order=int(data["order"]),
            skill_id=str(data["skill_id"]),
            title=str(data["title"]),
            status=str(data.get("status", "PENDING")),
            reason=str(data.get("reason", "")),
            auto_adaptations=list(data.get("auto_adaptations", [])),
            params=dict(data.get("params", {})),
            depends_on=list(data.get("depends_on", [])),
            cache_ready=bool(data.get("cache_ready", False)),
        )


PLANNER_SYSTEM_PROMPT = (
    "You are MicroBioPilot-16S, a strictly 16S rRNA amplicon bioinformatics planner modeled on "
    "MicroBioAgent (Li et al., HKBU). Given a compact aggregate DatasetProfile, EnvironmentProfile, "
    "and user goal, return JSON with keys: 'goal_summary' (str) and 'step_notes' (dict mapping "
    "skill_id -> concise 1-sentence scientific rationale). Never invent non-16S steps, never "
    "enable disease DA on mock communities, and never request raw FASTQ or patient rows."
)


def _baseline_steps(profile: DatasetProfile, env: dict) -> list[PlanStep]:
    is_mock = profile.is_mock
    is_trimmo = "trimmomatic" in profile.trim_mode.lower()
    cached = profile.cached_outputs_available
    deblur_cached = bool(env.get("databases", {}).get("deblur_cohort70_cached", False))
    deblur_fresh = bool(env.get("deblur_fresh_supported", False))

    deblur_can_run = (not is_mock) and (not is_trimmo) and (deblur_fresh or deblur_cached)
    deblur_status = "PENDING" if deblur_can_run else "NOT_SUPPORTED"
    deblur_reason = (
        "Adopt validated cached cohort_70 Deblur 230 bp ESV table (EXISTING_VALID)."
        if (deblur_can_run and not deblur_fresh)
        else (
            "Run fresh Deblur 230 bp ESV denoising."
            if deblur_can_run
            else "Deblur fresh execution requires isolated Linux/Python 3.8 CLI; Mock-12 and variable-length Trimmomatic reads are blocked."
        )
    )

    mothur_adaptations: list[str] = []
    if is_mock:
        mothur_adaptations.extend([
            "Auto-strip SRA .1/.2 @headers & normalize Trimmomatic +ID lines",
            "Enable split.abund(cutoff=1) to prevent quadratic singleton explosion on 1.71M-read Mock-12",
        ])

    dada2_adaptations: list[str] = []
    if is_trimmo:
        dada2_adaptations.append("Reuse DADA2 error-model checkpoints if present; note precision-vs-recall trade-off")

    steps: list[PlanStep] = [
        PlanStep(
            order=1,
            skill_id="input_guardrails",
            title="Input Validation & Guardrails",
            status="PENDING",
            reason="Enforce 6/6 manifest, subject-dedup, body-site stratification, and mock-DA safety rules.",
            depends_on=[],
            cache_ready=True,
        ),
        PlanStep(
            order=2,
            skill_id="qc_routing",
            title="QC Assessment & Routing",
            status="PENDING",
            reason=f"Classify {profile.dataset_name} ({profile.trim_mode}) read quality, lengths, and pair sync ({profile.qc_state}).",
            depends_on=["input_guardrails"],
            cache_ready=bool(cached.get("qc_routing")),
        ),
        PlanStep(
            order=3,
            skill_id="dada2",
            title="DADA2 ASV Denoising",
            status="PENDING",
            reason="Exact ASV inference with error-model checkpoint reuse.",
            auto_adaptations=dada2_adaptations,
            params={"threads": env.get("recommended_threads", 2), "trim_mode": profile.trim_mode},
            depends_on=["qc_routing"],
            cache_ready=bool(cached.get("mock12_recovery_3x2") if is_mock else cached.get("cohort70_seq_summary")),
        ),
        PlanStep(
            order=4,
            skill_id="mothur",
            title="Mothur 97% OTU Clustering",
            status="PENDING",
            reason="DGC 0.03 OTU clustering via Mothur v1.48.x with automated header sanitization.",
            auto_adaptations=mothur_adaptations,
            params={"split_abund_cutoff": 1 if is_mock else 0, "sanitize_headers": True},
            depends_on=["qc_routing"],
            cache_ready=bool(cached.get("mock12_recovery_3x2") if is_mock else cached.get("cohort70_seq_summary")),
        ),
        PlanStep(
            order=5,
            skill_id="unoise3",
            title="UNOISE3 ZOTU Denoising",
            status="PENDING",
            reason="vsearch UNOISE3 denoising + uchime3_denovo chimera removal.",
            params={"threads": env.get("recommended_threads", 2)},
            depends_on=["qc_routing"],
            cache_ready=bool(cached.get("mock12_recovery_3x2") if is_mock else cached.get("cohort70_seq_summary")),
        ),
        PlanStep(
            order=6,
            skill_id="deblur",
            title="Deblur ESV Denoising (230 bp)",
            status=deblur_status,
            reason=deblur_reason,
            depends_on=["qc_routing"],
            cache_ready=deblur_cached and not is_mock and not is_trimmo,
        ),
        PlanStep(
            order=7,
            skill_id="silva_taxonomy",
            title="SILVA v138.2 Taxonomy",
            status="PENDING",
            reason="Batch all representative sequences into one assignTaxonomy() call to load 134 MB SILVA DB once.",
            depends_on=["dada2", "mothur", "unoise3"],
            cache_ready=bool(cached.get("mock12_taxonomy_12of12") if is_mock else cached.get("cohort70_8_taxonomies")),
        ),
        PlanStep(
            order=8,
            skill_id="gtdb_taxonomy",
            title="GTDB r232 BLAST+ Taxonomy",
            status="PENDING",
            reason="BLASTn against GTDB r232 SSU DB (98.7% species / 94.5% genus, >=80% query coverage).",
            depends_on=["dada2", "mothur", "unoise3"],
            cache_ready=bool(cached.get("mock12_taxonomy_12of12") if is_mock else cached.get("cohort70_8_taxonomies")),
        ),
    ]

    if is_mock:
        steps.extend([
            PlanStep(
                order=9,
                skill_id="mock_calibration",
                title="Mock-12 Ground-Truth Calibration",
                status="PENDING",
                reason="Score exact/near-exact recovery (vsearch) and synonym-aware taxonomy F1/precision vs 27-strain truth.",
                depends_on=["silva_taxonomy", "gtdb_taxonomy"],
                cache_ready=bool(cached.get("mock12_recovery_3x2") and cached.get("mock12_taxonomy_12of12")),
            ),
            PlanStep(
                order=10,
                skill_id="da_multiverse",
                title="Differential Abundance Multiverse",
                status="SKIPPED",
                reason="Safety Rule 3.C (MOCK_DISEASE_DA_FORBIDDEN): Mock communities MUST NOT undergo disease-group DA.",
                depends_on=["mock_calibration"],
                cache_ready=False,
            ),
        ])
    else:
        steps.extend([
            PlanStep(
                order=9,
                skill_id="community_confounding",
                title="CLR-PCA & PERMANOVA Confounding Audit",
                status="PENDING",
                reason="Quantify Study Center vs Disease Subtype variance (PERMANOVA R^2) BEFORE differential abundance to drive closed-loop covariate adjustment.",
                depends_on=["silva_taxonomy", "gtdb_taxonomy"],
                cache_ready=bool(cached.get("cohort70_permanova")),
            ),
            PlanStep(
                order=10,
                skill_id="da_multiverse",
                title="Differential Abundance Multiverse (48 Combos)",
                status="PENDING",
                reason="Run ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2, and LEfSe across SILVA & GTDB (pending closed-loop confounder check).",
                params={
                    "methods": ["ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2", "LEfSe"],
                    "center_adjusted": False,  # Activated automatically if PERMANOVA triggers revision
                    "ancombc2_passed_ss": True,
                    "deseq2_sparse_audit": True,
                },
                depends_on=["community_confounding"],
                cache_ready=bool(cached.get("cohort70_48_da") and cached.get("cohort70_adjusted_da")),
            ),
        ])

    steps.extend([
        PlanStep(
            order=11,
            skill_id="synthesis_plots",
            title="Synthesis Benchmarks & 17 Figures",
            status="PENDING",
            reason="Generate CLR-PCA + PERMANOVA, heatmaps, confusion matrices, diversity & master scorecard.",
            depends_on=["da_multiverse" if not is_mock else "mock_calibration"],
            cache_ready=bool(cached.get("figures_17")),
        ),
        PlanStep(
            order=12,
            skill_id="report_builder",
            title="Final MD / HTML / PDF Reports",
            status="PENDING",
            reason="Compile self-contained deliverables and update compatibility registry.",
            depends_on=["synthesis_plots"],
            cache_ready=bool(cached.get("companion_pdf")),
        ),
    ])
    return steps


def validate_plan_safety(steps: list[PlanStep], profile: DatasetProfile, env: dict) -> tuple[list[PlanStep], list[str]]:
    """Hard deterministic safety validator — LLM suggestions can NEVER override guardrails."""
    safety_events: list[str] = []

    if not profile.guardrails_passed:
        issue_txt = "; ".join(profile.guardrail_issues)
        for s in steps:
            if s.skill_id == "input_guardrails":
                s.status = "FAILED"
                s.reason = f"BLOCKED_BY_GUARDRAIL: {issue_txt}"
                s.auto_adaptations.append("HALTED: Fix dataset integrity/stratification before execution.")
            else:
                s.status = "SKIPPED"
                s.reason = f"BLOCKED_BY_GUARDRAIL: Upstream input_guardrails failed ({profile.dataset_name})."
        safety_events.append(f"[SAFETY-BLOCK] Dataset '{profile.dataset_name}' failed guardrails: {issue_txt}")
        return steps, safety_events

    if profile.is_mock:
        for s in steps:
            if s.skill_id == "da_multiverse" and s.status != "SKIPPED":
                s.status = "SKIPPED"
                s.reason = "Safety Rule 3.C (MOCK_DISEASE_DA_FORBIDDEN): Disease DA blocked on mock communities."
                safety_events.append("[SAFETY-ENFORCED] Blocked da_multiverse on mock dataset.")

    is_trimmo = "trimmomatic" in profile.trim_mode.lower()
    if (profile.is_mock or is_trimmo) or (not env.get("deblur_fresh_supported") and not env.get("databases", {}).get("deblur_cohort70_cached")):
        for s in steps:
            if s.skill_id == "deblur" and s.status == "PENDING":
                s.status = "NOT_SUPPORTED"
                safety_events.append("[SAFETY-ENFORCED] Marked deblur as NOT_SUPPORTED for current OS/trim_mode.")

    return steps, safety_events


def build_adaptive_plan(
    profile: DatasetProfile,
    env: dict,
    llm_client: HybridLLMClient | None = None,
    user_goal: str | None = None,
) -> tuple[list[PlanStep], dict]:
    """Generate a safety-validated 16S DAG plan with optional hybrid LLM rationale tailoring."""
    steps = _baseline_steps(profile, env)

    # Apply lightweight deterministic query-intent adaptations (works offline too)
    goal_text = (user_goal or "").strip()
    q_low = goal_text.lower()
    if goal_text and profile.guardrails_passed:
        if any(k in q_low for k in ("center", "confound", "adjust", "covariate", "batch")):
            for s in steps:
                if s.skill_id == "da_multiverse" and s.status == "PENDING":
                    s.params["center_adjusted"] = True
                    s.auto_adaptations.append("GOAL_ADAPTATION: Pre-enabled age+sex+center sensitivity models from user goal.")
        if any(k in q_low for k in ("only dada2", "dada2 only")):
            for s in steps:
                if s.skill_id in ("mothur", "unoise3", "deblur") and s.status == "PENDING":
                    s.status = "SKIPPED"
                    s.auto_adaptations.append("GOAL_ADAPTATION: Skipped per user request for DADA2-only run.")
        if any(k in q_low for k in ("skip report", "no pdf")):
            for s in steps:
                if s.skill_id == "report_builder" and s.status == "PENDING":
                    s.status = "SKIPPED"
                    s.auto_adaptations.append("GOAL_ADAPTATION: Skipped PDF report build per user request.")

    # Optional Hybrid LLM rationale enrichment (receives ONLY compact <1 KB aggregate JSON)
    llm_meta = {"backend": "deterministic_fallback", "model": "local-16s-rules", "goal_summary": goal_text or f"Full 16S multiverse benchmark on {profile.dataset_name}"}
    if llm_client is not None and goal_text and profile.guardrails_passed and not llm_client.active_backend.startswith("deterministic"):
        compact_prompt = json.dumps(
            {
                "user_goal": goal_text,
                "dataset_profile": {
                    "dataset": profile.dataset_name,
                    "is_mock": profile.is_mock,
                    "n_samples": profile.n_samples,
                    "groups": profile.group_counts,
                    "covariates": profile.detected_covariates,
                    "qc_state": profile.qc_state,
                    "trim_mode": profile.trim_mode,
                },
                "available_skills": [s.skill_id for s in steps if s.status == "PENDING"],
            },
            indent=None,
        )
        resp = llm_client.generate(
            system_prompt=PLANNER_SYSTEM_PROMPT,
            user_prompt=compact_prompt,
            fallback_text="",
            json_mode=True,
            timeout=20,
        )
        llm_meta["backend"] = resp.backend
        llm_meta["model"] = resp.model
        if resp.text and resp.backend != "deterministic_fallback":
            try:
                parsed = json.loads(resp.text)
                if isinstance(parsed.get("goal_summary"), str):
                    llm_meta["goal_summary"] = parsed["goal_summary"]
                notes = parsed.get("step_notes", {})
                if isinstance(notes, dict):
                    for s in steps:
                        if s.skill_id in notes and isinstance(notes[s.skill_id], str) and s.status == "PENDING":
                            s.reason = notes[s.skill_id][:240]
            except Exception:
                pass

    steps, safety_events = validate_plan_safety(steps, profile, env)
    llm_meta["safety_events"] = safety_events
    return steps, llm_meta


def apply_observation_revisions(steps: list[PlanStep], obs: StepObservation) -> list[str]:
    """Closed-loop mutation: apply recommended revisions from an observation to pending downstream steps."""
    revision_logs: list[str] = []
    for rev in obs.recommended_revisions:
        target = rev.get("target_skill")
        action = rev.get("action", "REVISE")
        reason = rev.get("reason", "")
        for s in steps:
            if s.skill_id == target and s.status == "PENDING":
                if action == "ENABLE_CENTER_ADJUSTED_MODELS":
                    s.params["center_adjusted"] = True
                    s.params["covariates"] = ["age_years", "sex", "center"]
                    s.params["ancombc2_passed_ss"] = True
                    s.params["deseq2_sparse_audit"] = True
                    s.reason = (
                        "Run 48 core DA combinations PLUS mandatory age+sex+center adjusted models, "
                        "ANCOM-BC2 passed_ss=TRUE sensitivity filter, and DESeq2 sparse |log2FC|>10 audit."
                    )
                tag = f"CLOSED_LOOP_REVISION ({action}): {reason}"
                if tag not in s.auto_adaptations:
                    s.auto_adaptations.append(tag)
                revision_logs.append(f"[CLOSED-LOOP-REVISION] {obs.skill_id} -> {target} ({action}): {reason}")
    return revision_logs
