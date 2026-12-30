#!/usr/bin/env python3
"""
MicroBioPilot-16S — Bacteria-Themed Autonomous Agent & Multiverse GUI (Stages 2 & 3)

Run locally:
    streamlit run app/streamlit_app.py

Connects directly to:
  - agent/microbio_agent.py (closed-loop planner, async job queue, scientific critic, grounded Q&A)
  - results/ & docs/ verified Stage 1 outputs and 17 publication-grade figures
"""
from __future__ import annotations

import json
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
    return MicroBioPilotAgent(repo_root=REPO)


agent = get_agent()

# Sidebar navigation
st.sidebar.markdown("## 🧫 MicroBioPilot-16S")
st.sidebar.caption("Closed-Loop 16S Multiverse Agent\nInspired by *MicroBioAgent* (Li et al., 2026)")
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

dataset_choice = st.sidebar.selectbox("Target Dataset", ["cohort_70", "mock_12", "pilot_24"])
trim_choice = st.sidebar.selectbox("Trimming Strategy", ["pipeline_trimmed", "trimmomatic_paired"])
st.sidebar.divider()
st.sidebar.success("Privacy: 100% local execution — FASTQ & patient metadata never leave disk.")

# Hero header
st.markdown(
    """
    <div class="hero-box">
      <h1>🦠 MicroBioPilot-16S — Autonomous Microbiome Lab</h1>
      <p style="margin:0 0 0.6rem 0;opacity:0.92;">
        Closed-loop planning, asynchronous execution, Mock-12 ground-truth calibration &amp; 48-combination differential abundance multiverse.
      </p>
      <span class="hero-pill">✅ 8/8 Cohort-70 Taxonomies</span>
      <span class="hero-pill">✅ 48/48 Core DA</span>
      <span class="hero-pill">✅ 99.98% Mock-12 Recovery</span>
      <span class="hero-pill">✅ 17 Figures</span>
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

    st.subheader("🔄 Live Adaptive Plan Preview")
    plan = agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice)
    st.dataframe(
        pd.DataFrame([
            {
                "Step": s.order,
                "Skill": s.title,
                "Status": s.status,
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
    st.subheader("🤖 Closed-Loop Scientific Critic Findings")
    critic = agent.run_scientific_critic()
    for f in critic["findings"]:
        icon = {"PASS": "✅", "WARNING": "⚠️", "HIGHLIGHT": "✨", "INFO": "ℹ️"}.get(f["severity"], "•")
        with st.expander(f"{icon} [{f['severity']}] {f['area']} — {f['title']}", expanded=(f["severity"] in ("WARNING", "HIGHLIGHT"))):
            st.write(f["detail"])

    st.subheader("💬 Grounded Microbiome Agent Chat")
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

    st.subheader("⚡ Asynchronous Plan Revision Demo")
    if st.button("Launch Simulated Async Mock-12 Check & Revise Pending DA Plan"):
        agent.build_plan(dataset=dataset_choice, trim_mode=trim_choice)
        agent.jobs.submit("mock_calibration", lambda: "Mock-12 6/6 sequence + 12/12 taxonomy verified.")
        agent.revise_pending_plan("da_multiverse", "PENDING", "Prioritize center-adjusted ANCOM-BC2 + sparse DESeq2 guard.")
        st.success("Submitted background job and revised pending DA step mid-run!")
        st.json({"jobs": agent.jobs.list_jobs(), "events": agent.events})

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
        ("FINAL_PIPELINE_REPORT.pdf (18 pages, 17 figures)", "docs/FINAL_PIPELINE_REPORT.pdf"),
        ("FINAL_PIPELINE_REPORT.html (self-contained)", "docs/FINAL_PIPELINE_REPORT.html"),
        ("FINAL_PROJECT_AUDIT.md", "docs/FINAL_PROJECT_AUDIT.md"),
        ("SCRIPT_IO_CONTRACTS.md", "docs/SCRIPT_IO_CONTRACTS.md"),
        ("compatibility-registry.csv (48/48 verified)", "docs/compatibility-registry.csv"),
    ]:
        p = REPO / rel
        if p.exists():
            st.download_button(f"⬇️ Download {label}", data=p.read_bytes(), file_name=p.name, use_container_width=True)
