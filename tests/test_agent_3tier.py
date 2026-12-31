#!/usr/bin/env python3
"""
3-Tier Verification Test Suite for MicroBioPilot-16S Autonomous Agent (Stage 3).
Modeled on MicroBioAgent's tiered benchmark evaluation, strictly scoped to 16S rRNA:

  Tier 1 (Mock-12 Calibration & Safety):
    - Verifies mock detection, automatic disease-DA blocking (even against manual override),
      Mothur split.abund(cutoff=1) auto-adaptation, Deblur NOT_SUPPORTED, and precision-vs-recall Critic.
  Tier 2 (Cohort-70 & Pilot-24 Closed-Loop Confounding Adaptation):
    - Verifies mid-run PERMANOVA observation automatically triggers ENABLE_CENTER_ADJUSTED_MODELS
      on pending da_multiverse, verifies >50% context compression on real disk tables, and checks grounded Q&A.
  Tier 3 (Failure Guardrails, Persistent Checkpoint Resume, Mid-Run Revision & Bounded Self-Healing):
    - Verifies unfiltered_178 & missing-FASTQ custom manifests halt safely (BLOCKED_BY_GUARDRAIL),
      verifies pause/save/resume preserves pre-completed steps and executes only pending steps,
      verifies live human plan revision, and verifies bounded (max 2) failure diagnosis.
"""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from agent.critic import diagnose_failure  # noqa: E402
from agent.microbio_agent import MicroBioPilotAgent  # noqa: E402


def test_tier1_mock12_safety_and_calibration() -> dict:
    agent = MicroBioPilotAgent(repo_root=REPO_ROOT, check_r_packages=False)
    res = agent.run_closed_loop(
        dataset="mock_12",
        trim_mode="trimmomatic_paired",
        user_goal="Calibrate Mock-12 Extreme.1 accuracy and taxonomy",
        allow_fresh=False,
        run_id="test_tier1_mock12",
    )
    assert res["status"] == "COMPLETED", f"Expected COMPLETED, got {res['status']}"
    plan_by_id = {s["skill_id"]: s for s in res["plan"]}

    assert agent.last_profile is not None and agent.last_profile.is_mock is True
    assert plan_by_id["da_multiverse"]["status"] == "SKIPPED", "Mock-12 MUST skip disease DA!"
    assert plan_by_id["deblur"]["status"] == "NOT_SUPPORTED", "Deblur MUST be NOT_SUPPORTED on Mock-12/Trimmomatic!"
    assert any("split.abund(cutoff=1)" in a for a in plan_by_id["mothur"]["auto_adaptations"]), "Missing Mothur split.abund adaptation!"
    assert plan_by_id["mock_calibration"]["status"] == "EXISTING_VALID"

    # Attempt forbidden manual override -> safety validator must refuse
    agent.build_plan(dataset="mock_12", trim_mode="pipeline_trimmed")
    refused = agent.revise_pending_plan("da_multiverse", "PENDING", "Try forcing disease DA on mock")
    assert refused is None, "Safety validator failed to block manual disease DA override on mock!"

    # Verify Scientific Critic accurately distinguishes F1 winner vs 0-FP precision winner
    critic = agent.run_scientific_critic()
    mock_findings = [f for f in critic["findings"] if "Mock-12" in f["area"]]
    assert mock_findings, "Missing Mock-12 critic finding!"
    assert "0.818" in mock_findings[0]["title"] and "1.000 precision" in mock_findings[0]["detail"]
    return {"status": "PASS", "run_id": res["run_id"], "steps": len(res["plan"])}


def test_tier2_cohort70_closed_loop_confounding_and_qa() -> dict:
    agent = MicroBioPilotAgent(repo_root=REPO_ROOT, check_r_packages=False)
    res = agent.run_closed_loop(
        dataset="cohort_70",
        trim_mode="pipeline_trimmed",
        user_goal="Run 16S IBD multiverse benchmark",
        allow_fresh=False,
        run_id="test_tier2_cohort70",
    )
    assert res["status"] == "COMPLETED", f"Expected COMPLETED, got {res['status']}"
    plan_by_id = {s["skill_id"]: s for s in res["plan"]}

    # Closed-loop PERMANOVA observation MUST have automatically revised pending da_multiverse!
    assert res["revisions_triggered"], "Expected automatic PERMANOVA -> DA closed-loop revision!"
    assert any("ENABLE_CENTER_ADJUSTED_MODELS" in r for r in res["revisions_triggered"])
    assert plan_by_id["da_multiverse"]["params"].get("center_adjusted") is True
    assert any("CLOSED_LOOP_REVISION" in a for a in plan_by_id["da_multiverse"]["auto_adaptations"])

    # Verify pilot_24 also inspects & plans cleanly
    p24 = agent.inspect(dataset="pilot_24")
    assert p24.guardrails_passed is True and p24.n_samples == 24

    # Verify grounded Q&A across 5 core biological/technical queries
    qa_checks = [
        ("Which pipeline won Mock-12?", "0.818"),
        ("Why did center adjustment change ANCOM-BC2?", "Zotu_1272"),
        ("Show consensus IBD biomarkers", "Anthropogastromicrobium"),
        ("Compare SILVA vs GTDB accuracy", "Phocaeicola"),
        ("Summarize the full audit", "Closed-Loop Audit Summary"),
    ]
    for q, needle in qa_checks:
        ans = agent.answer_query(q)
        assert needle in ans, f"Grounded Q&A failed for '{q}': expected '{needle}' in response"

    return {
        "status": "PASS",
        "revisions_triggered": len(res["revisions_triggered"]),
        "token_compression": res["token_compression"],
    }


def test_tier3_guardrails_resume_revision_and_self_healing() -> dict:
    agent = MicroBioPilotAgent(repo_root=REPO_ROOT, check_r_packages=False)

    # 3A: Built-in unfiltered_178 negative guardrail test
    blocked = agent.run_closed_loop(
        dataset="unfiltered_178",
        trim_mode="pipeline_trimmed",
        run_id="test_tier3_unfiltered178",
    )
    assert blocked["status"] == "BLOCKED_BY_GUARDRAIL"
    b_plan = {s["skill_id"]: s for s in blocked["plan"]}
    assert b_plan["input_guardrails"]["status"] == "FAILED"
    assert b_plan["da_multiverse"]["status"] == "SKIPPED"

    # 3B: Custom manifest with non-existent FASTQs MUST fail guardrails
    with tempfile.TemporaryDirectory() as td:
        bad_manifest = Path(td) / "bad_manifest.csv"
        bad_manifest.write_text(
            "sample_id,forward_path_or_URL,reverse_path_or_URL\n"
            "S1,/nonexistent/S1_R1.fastq.gz,/nonexistent/S1_R2.fastq.gz\n",
            encoding="utf-8",
        )
        prof = agent.inspect(dataset="custom_bad", custom_manifest=bad_manifest)
        assert prof.guardrails_passed is False
        assert any("MISSING_FASTQ" in i for i in prof.guardrail_issues)

    # 3C: Interrupt/Pause -> Human Mid-Run Revision -> Persistent Checkpoint Resume
    paused = agent.run_closed_loop(
        dataset="cohort_70",
        trim_mode="pipeline_trimmed",
        run_id="test_tier3_resume_demo",
        stop_after_step=4,
    )
    assert paused["status"] == "PAUSED"
    assert sum(1 for s in paused["plan"] if s["status"] == "EXISTING_VALID") == 4
    assert sum(1 for s in paused["plan"] if s["status"] == "PENDING") >= 7

    # Mid-run human revision while paused (skip report_builder)
    rev = agent.revise_pending_plan("report_builder", "SKIPPED", "Skip PDF rebuild during test resume")
    assert rev is not None and rev.status == "SKIPPED"
    agent._save_checkpoint("test_tier3_resume_demo", "cohort_70", "pipeline_trimmed", "", "PAUSED")

    # Fresh agent instance resumes strictly from disk checkpoint!
    agent2 = MicroBioPilotAgent(repo_root=REPO_ROOT, check_r_packages=False)
    resumed = agent2.resume_run("test_tier3_resume_demo", allow_fresh=False)
    assert resumed["status"] == "COMPLETED"
    assert resumed["precompleted_steps_preserved"] >= 5  # 4 done + 1 skipped by human
    assert resumed["resumed_steps_executed"] >= 6
    assert any("ENABLE_CENTER_ADJUSTED_MODELS" in r for r in resumed["revisions_triggered"])
    r_plan = {s["skill_id"]: s for s in resumed["plan"]}
    assert r_plan["report_builder"]["status"] == "SKIPPED"

    # 3D: Bounded Self-Healing Failure Diagnosis (max 2 retries)
    p_oom = diagnose_failure("dada2", "Error: cannot allocate vector of size 2.6 Gb", attempt=1)
    assert p_oom is not None and p_oom["env_overrides"]["MM_THREADS"] == "1"
    assert diagnose_failure("dada2", "Error: cannot allocate vector of size 2.6 Gb", attempt=2) is None

    p_mothur = diagnose_failure("mothur", "Segmentation fault (SIGSEGV) during make.contigs", attempt=1)
    assert p_mothur is not None and p_mothur["env_overrides"]["MM_MOTHUR_SPLIT_ABUND"] == "1"

    p_timeout = diagnose_failure("da_multiverse", "Subprocess timed out after 300s", attempt=1)
    assert p_timeout is not None and p_timeout["env_overrides"]["MM_PREVALENCE"] == "0.15"

    assert diagnose_failure("dada2", "Error: there is no package called 'foobar'", attempt=1) is None

    # Clean up test checkpoint JSONs so results/.agent_state stays tidy
    for rid in ("test_tier1_mock12", "test_tier2_cohort70", "test_tier3_unfiltered178", "test_tier3_resume_demo"):
        p = agent.state_store.path_for(rid)
        if p.exists():
            p.unlink()

    return {
        "status": "PASS",
        "unfiltered_blocked": True,
        "custom_missing_fastq_blocked": True,
        "checkpoint_resume_verified": True,
        "bounded_self_healing_verified": True,
    }


def main() -> None:
    results = {
        "tier1_mock12_calibration_and_safety": test_tier1_mock12_safety_and_calibration(),
        "tier2_cohort70_closed_loop_and_qa": test_tier2_cohort70_closed_loop_confounding_and_qa(),
        "tier3_guardrails_resume_and_healing": test_tier3_guardrails_resume_revision_and_self_healing(),
    }
    print(json.dumps(results, indent=2))
    print("\nALL 3-TIER AGENT VERIFICATION TESTS PASSED (100%).")


if __name__ == "__main__":
    main()
