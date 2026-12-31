#!/usr/bin/env python3
"""
MicroBioPilot-16S — Bacteria-Themed Autonomous Agent & Multiverse GUI (Stages 2 & 3)

Run locally:
    streamlit run app/streamlit_app.py

Connects directly to the 6-module MicroBioPilot-16S Agent:
  - agent/inspector.py    (local-only 16S dataset inspection & guardrails)
  - agent/env_probe.py    (live local 16S tool & SILVA/GTDB DB probe)
  - agent/llm_client.py   (Hybrid Gemini Free Tier / OpenAI / Ollama / Offline fallback)
  - agent/planner.py      (closed-loop DAG planner + safety validator + auto-revision)
  - agent/async_runner.py (async subprocess engine + EXISTING_VALID cache + checkpoint resume)
  - agent/critic.py       (context compressor + bounded self-healing + scientific critic)
"""
from __future__ import annotations

import sys
from pathlib import Path
import pandas as pd
import streamlit as st

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from agent.microbio_agent import MicroBioPilotAgent  # noqa: E402

st.set_page_config(
    page_title="MicroBioPilot-16S • Autonomous Microbiome Agent",
    page_icon="🧫",
    layout="wide",
    initial_sidebar_state="expanded",
)

# Custom bio-luminescent Petri-dish bacteria theme
st.markdown(
    """
    <style>
    .stApp {
        background: radial-gradient(circle at 12% 10%, rgba(16, 185, 129, 0.08), transparent 40%),
                    radial-gradient(circle at 88% 85%, rgba(6, 182, 212, 0.08), transparent 42%);
    }
    .hero-box {
        background: linear-gradient(135deg, #064e3b 0%, #0f766e 52%, #0e7490 100%);
        color: #f0fdfa;
        padding: 1.5rem 1.8rem;
        border-radius: 16px;
        margin-bottom: 1.2rem;
        border: 1px solid rgba(94, 234, 212, 0.35);
        box-shadow: 0 8px 28px rgba(6, 78, 59, 0.25);
    }
    .hero-box h1 { margin: 0 0 0.3rem 0; font-size: 2rem; color: #ffffff; }
    .hero-pill {
        display: inline-block;
        background: rgba(255, 255, 255, 0.16);
        border: 1px solid rgba(153, 246, 228, 0.45);
        padding: 0.18rem 0.65rem;
        border-radius: 999px;
        font-size: 0.78rem;
        margin-right: 0.35rem;
    }
    </style>
    """,
    unsafe_allow_html=True,
)


@st.cache_resource
def get_agent() -> MicroBioPilotAgent:
    return MicroBioPilotAgent(repo_root=REPO, check_r_packages=False)


agent = get_agent()

# Sidebar navigation & agent configuration
st.sidebar.markdown("## 🧫 MicroBioPilot-16S")
st.sidebar.caption("Closed-Loop 16S Multiverse Agent (v2.0)\nInspired by *MicroBioAgent* (Li et al., 2026)")
page = st.sidebar.radio(
    "Navigate",
    [
        "🧬 Overview & Pipeline Map",
        "🤖 Autonomous Agent Console",
        "🧫 Cohort-70 Multiverse Lab",
        "🔬 Mock-12 Ground-Truth Lab",
        "📊 DA Multiverse (48/48)",
        "📄 Reports & Downloads",
    ],
)

dataset_map = {
    "cohort_70 (70 IBD/Control Rectal Biopsies)": "cohort_70",
    "mock_12 (Extreme.1 27-Strain Truth)": "mock_12",
    "pilot_24 (24-Sample Pilot Subset)": "pilot_24",
    "unfiltered_178 (Negative Guardrail Test)": "unfiltered_178",
}
dataset_label = st.sidebar.selectbox("Target 16S Dataset", list(dataset_map.keys()))
dataset_choice = dataset_map[dataset_label]
trim_choice = st.sidebar.selectbox("Trimming Strategy", ["pipeline_trimmed", "trimmomatic_paired"])

st.sidebar.divider()
st.sidebar.markdown("### 🧠 Hybrid LLM Backend")
session_gemini_key = st.sidebar.text_input(
    "Optional Gemini Free-Tier API Key (session-only)",
    type="password",
    help="Leave blank to use `.env` or 100% free offline deterministic mode. Never written to disk.",
)
if session_gemini_key.strip():
    agent.llm.gemini_key = session_gemini_key.strip()
st.sidebar.info(f"Active Planner/Chat: `{agent.llm.active_backend}`")
st.sidebar.success("Privacy: 100% local execution — raw FASTQ & participant rows never leave disk.")

# Hero header
st.markdown(
    """
    <div class="hero-box">
      <h1>🦠 MicroBioPilot-16S — Autonomous Microbiome Lab</h1>
      <p style="margin:0 0 0.6rem 0;opacity:0.92;">
        Strictly 16S rRNA closed-loop planning, asynchronous execution, checkpoint resume, Mock-12 calibration &amp; 48-combination DA multiverse.
      </p>
      <span class="hero-pill">✅ 6-Module MicroBioAgent</span>
      <span class="hero-pill">✅ 8/8 Cohort-70 Taxonomies</span>
      <span class="hero-pill">✅ 48/48 Core DA</span>
      <span class="hero-pill">✅ 99.98% Mock-12 Recovery</span>
      <span class="hero-pill">✅ 6/6 Guardrails</span>
    </div>
    """,
    unsafe_allow_html=True,
)

# -----------------------------------------------------------------------
# Pages
# -----------------------------------------------------------------------
if page == "🧬 Overview & Pipeline Map":
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Taxonomy Tables", "8 / 8", "SILVA + GTDB")
    c2.metric("Core DA Grid", "48 / 48", "+ Center Sensitivity")
    c3.metric("Mock-12 Exact Reads", "99.98%", "3×2 Matrix Done")
    c4.metric("Verified Figures", "17 / 17", "220 DPI Ready")

    # Live Environment & Dataset Profile Strip
    env = agent.env
    profile = agent.inspect(dataset=dataset_choice, trim_mode=trim_choice)
    e1, e2 = st.columns(2)
    with e1:
        st.subheader("🛠️ Local 16S Environment Readiness")
        tools_rows = [
            {
                "Tool": name,
                "Status": "✅ Ready" if info["available"] else "⚠️ Not Found",
                "Version / Path": info["version"] or "—",
            }
            for name, info in env["tools"].items()
        ]
        st.dataframe(pd.DataFrame(tools_rows), use_container_width=True, hide_index=True)
        dbs = env["databases"]
        st.caption(
            f"SILVA v138.2: {'✅' if dbs['silva_v138_2_ready'] else '⚠️'} | "
            f"GTDB r232: {'✅' if dbs['gtdb_r232_ready'] else '⚠️'} | "
            f"Deblur cohort_70 cache: {'✅' if dbs['deblur_cohort70_cached'] else '⚠️'} | "
            f"Threads: {env['recommended_threads']}"
        )
    with e2:
        st.subheader("🔍 Local Dataset Profile & Guardrail Gate")
        if profile.guardrails_passed:
            st.success(
                f"GUARDRAILS PASSED — `{profile.dataset_name}` | Samples: `{profile.n_samples}` | "
                f"Subjects: `{profile.n_unique_subjects}` | QC State: `{profile.qc_state}`"
            )
        else:
            st.error(f"GUARDRAILS BLOCKED EXECUTION — `{profile.dataset_name}`")
            for iss in profile.guardrail_issues:
                st.warning(f"• {iss}")
        st.json({
            "is_mock": profile.is_mock,
            "body_sites": profile.body_sites,
            "group_counts": profile.group_counts,
            "detected_covariates": profile.detected_covariates,
            "qc_state": profile.qc_state,
        })

    st.subheader("🔄 Live Adaptive 16S DAG Plan Preview")
    plan = agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice)
    st.dataframe(
        pd.DataFrame([
            {
                "Step": s.order,
                "Skill": s.title,
                "Status": s.status,
                "Cache Ready": "✅" if s.cache_ready else "—",
                "Rationale": s.reason,
                "Auto-Adaptations": "; ".join(s.auto_adaptations) or "—",
            }
            for s in plan
        ]),
        use_container_width=True,
        hide_index=True,
    )
    st.subheader("🏆 Master Benchmarking Scorecard")
    sc_img = REPO / "results/figures/benchmark/bench_09_master_benchmark_scorecard.png"
    if sc_img.exists():
        st.image(str(sc_img), use_container_width=True)

elif page == "🤖 Autonomous Agent Console":
    st.subheader("🚀 Closed-Loop 16S Planning, Async Execution & Mid-Run Revision")
    goal_input = st.text_input(
        "Describe your 16S analysis goal:",
        value="Benchmark 16S pipelines, test for study-center confounding, and identify robust IBD biomarkers",
    )

    col_a, col_b, col_c = st.columns([1.2, 1.4, 1.2])
    if col_a.button("1. Build Adaptive 16S Plan", use_container_width=True):
        agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice, user_goal=goal_input)
        st.session_state["last_run_result"] = None

    allow_fresh = col_c.checkbox("Run fresh subprocesses (ignore cache)", value=False)
    if col_b.button("2. Execute Closed-Loop Run (Async)", type="primary", use_container_width=True):
        agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice, user_goal=goal_input)
        res = agent.run_closed_loop(
            dataset=dataset_choice,
            trim_mode=trim_choice,
            user_goal=goal_input,
            allow_fresh=allow_fresh,
        )
        st.session_state["last_run_result"] = res

    # Mid-run manual plan revision & checkpoint resume controls
    with st.expander("🛠️ Mid-Run Plan Revision & Persistent Checkpoint Resume", expanded=False):
        r1, r2, r3 = st.columns([1.2, 1, 2])
        skill_ids = [s.skill_id for s in agent.plan] if agent.plan else [s["id"] for s in agent.registry["skills"]]
        rev_skill = r1.selectbox("Pending Skill to Revise", skill_ids)
        rev_status = r2.selectbox("New Status", ["PENDING", "SKIPPED"])
        rev_note = r3.text_input("Revision Note", value="Prioritize center-adjusted ANCOM-BC2 + sparse DESeq2 guard.")
        if st.button("Apply Human Plan Revision"):
            if not agent.plan:
                agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice, user_goal=goal_input)
            updated = agent.revise_pending_plan(rev_skill, rev_status, rev_note)
            if updated:
                st.success(f"Revised `{rev_skill}` -> `{rev_status}`.")
            else:
                st.warning(f"Could not revise `{rev_skill}` (either already completed or blocked by safety guardrails).")

        saved_runs = agent.state_store.list_runs()
        if saved_runs:
            run_ids = [r["run_id"] for r in saved_runs]
            sel_run = st.selectbox("Saved Run Checkpoints (`results/.agent_state/`)", run_ids)
            if st.button("Resume Selected Checkpoint"):
                resumed = agent.resume_run(sel_run, allow_fresh=allow_fresh)
                st.session_state["last_run_result"] = resumed
                st.success(
                    f"Resumed `{sel_run}` — preserved {resumed['precompleted_steps_preserved']} completed step(s), "
                    f"executed {resumed['resumed_steps_executed']} pending step(s)."
                )

    # Display latest run results, automatic closed-loop revisions, and token savings
    run_res = st.session_state.get("last_run_result")
    if run_res:
        status = run_res["status"]
        if status == "BLOCKED_BY_GUARDRAIL":
            st.error(f"🛑 Run `{run_res['run_id']}` HALTED by Safety Guardrails: {'; '.join(run_res.get('guardrail_issues', []))}")
        else:
            st.success(f"✅ Run `{run_res['run_id']}` finished with status `{status}` (checkpoint saved).")

        tc = run_res.get("token_compression", {})
        m1, m2, m3 = st.columns(3)
        m1.metric("Raw Disk Data Inspected", f"{tc.get('raw_bytes_inspected', 0):,} B")
        m2.metric("Compressed Context", f"~{tc.get('compressed_tokens_est', 0):,} tok")
        m3.metric("Context Token Savings", f"{tc.get('token_savings_pct', 0.0)}%", "MicroBioAgent >50% target")

        if run_res.get("revisions_triggered"):
            st.warning("🔁 **Closed-Loop Automatic Revisions Triggered Mid-Run:**\n" + "\n".join(f"- {r}" for r in run_res["revisions_triggered"]))

        st.dataframe(
            pd.DataFrame([
                {
                    "Step": s["order"],
                    "Skill": s["title"],
                    "Status": s["status"],
                    "Auto-Adaptations": "; ".join(s.get("auto_adaptations", [])) or "—",
                }
                for s in run_res["plan"]
            ]),
            use_container_width=True,
            hide_index=True,
        )

    st.divider()
    st.subheader("🤖 Closed-Loop Scientific Critic Findings")
    critic = agent.run_scientific_critic()
    for f in critic["findings"]:
        icon = {"PASS": "✅", "WARNING": "⚠️", "HIGHLIGHT": "✨", "INFO": "ℹ️"}.get(f["severity"], "•")
        with st.expander(f"{icon} [{f['severity']}] {f['area']} — {f['title']}", expanded=(f["severity"] in ("WARNING", "HIGHLIGHT"))):
            st.write(f["detail"])

    st.subheader("💬 Grounded 16S Microbiome Agent Chat")
    prompt_chips = [
        "Which pipeline won Mock-12?",
        "Why did center adjustment change ANCOM-BC2?",
        "Show consensus IBD biomarkers",
        "Compare SILVA vs GTDB accuracy",
    ]
    cols = st.columns(len(prompt_chips))
    chosen = None
    for c, txt in zip(cols, prompt_chips):
        if c.button(txt, use_container_width=True):
            chosen = txt

    q = st.text_input("Ask the Agent anything about your verified 16S results:", value=chosen or "")
    if q:
        st.markdown(agent.answer_query(q))

elif page == "🧫 Cohort-70 Multiverse Lab":
    st.subheader("Cohort-70 CLR-PCA & Study Center Confounding")
    pm_p = REPO / "results/comparisons/cohort70_permanova_pca_summary.csv"
    if pm_p.exists():
        st.dataframe(pd.read_csv(pm_p), use_container_width=True, hide_index=True)
    for fn, cap in [
        ("bench_04_pca_cohort70_all_pipelines.png", "CLR-PCA (Subtype vs Study Center, PERMANOVA R² & p-value)"),
        ("bench_06_top25_genera_heatmap.png", "Clustered Top 25 Genera Relative Abundance Heatmap"),
        ("bench_07_alpha_diversity.png", "Alpha Diversity (Observed, Shannon, Simpson)"),
        ("bench_08_beta_diversity_concordance.png", "Bray-Curtis Beta-Diversity Concordance (2,415 sample pairs)"),
    ]:
        fp = REPO / "results/figures/benchmark" / fn
        if fp.exists():
            st.image(str(fp), caption=cap, use_container_width=True)

elif page == "🔬 Mock-12 Ground-Truth Lab":
    st.subheader("3 × 2 Full-Depth Sequence Recovery")
    st.dataframe(pd.read_csv(REPO / "results/comparisons/mock12_full_depth_recovery.csv"), use_container_width=True, hide_index=True)
    st.image(str(REPO / "results/figures/benchmark/bench_02_mock12_recovery.png"), use_container_width=True)
    st.subheader("12 / 12 Taxonomy Accuracy (SILVA v138.2 vs GTDB r232)")
    st.dataframe(pd.read_csv(REPO / "results/comparisons/mock12_taxonomy_accuracy.csv"), use_container_width=True, hide_index=True)
    st.image(str(REPO / "results/figures/benchmark/bench_03_mock12_taxonomy_accuracy.png"), use_container_width=True)
    st.image(str(REPO / "results/figures/benchmark/bench_05_mock12_confusion_matrices.png"), use_container_width=True)

elif page == "📊 DA Multiverse (48/48)":
    c48 = pd.read_csv(REPO / "docs/da_results_windows/combinations_48_summary.csv")
    f1, f2, f3 = st.columns(3)
    seq_f = f1.multiselect("Sequence Method", sorted(c48["sequence_method"].unique()), default=sorted(c48["sequence_method"].unique()))
    tax_f = f2.multiselect("Taxonomy DB", sorted(c48["taxonomy"].unique()), default=sorted(c48["taxonomy"].unique()))
    da_f = f3.multiselect("DA Method", sorted(c48["da_method"].unique()), default=sorted(c48["da_method"].unique()))
    view = c48[c48["sequence_method"].isin(seq_f) & c48["taxonomy"].isin(tax_f) & c48["da_method"].isin(da_f)]
    st.dataframe(view, use_container_width=True, hide_index=True)
    for fn in sorted((REPO / "results/figures/da").glob("da_*.png")):
        st.image(str(fn), caption=fn.name, use_container_width=True)

elif page == "📄 Reports & Downloads":
    st.subheader("Final Verified Deliverables")
    for label, rel in [
        ("MicrobiomePilot_Full_Project_Report.pdf (20 pages, Literature Comparison + Full Audit)", "docs/MicrobiomePilot_Full_Project_Report.pdf"),
        ("FINAL_PIPELINE_REPORT.pdf (18 pages, 17 figures)", "docs/FINAL_PIPELINE_REPORT.pdf"),
        ("FINAL_PIPELINE_REPORT.html (self-contained)", "docs/FINAL_PIPELINE_REPORT.html"),
        ("AGENT_AND_GUI_WORKFLOW_REPORT.md (Stage 3 MicroBioPilot-16S Docs)", "docs/AGENT_AND_GUI_WORKFLOW_REPORT.md"),
        ("FINAL_PROJECT_AUDIT.md", "docs/FINAL_PROJECT_AUDIT.md"),
        ("SCRIPT_IO_CONTRACTS.md", "docs/SCRIPT_IO_CONTRACTS.md"),
        ("compatibility-registry.csv (48/48 verified)", "docs/compatibility-registry.csv"),
    ]:
        p = REPO / rel
        if p.exists():
            st.download_button(f"⬇️ Download {label}", data=p.read_bytes(), file_name=p.name, use_container_width=True)
