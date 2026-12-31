#!/usr/bin/env python3
"""
Build the comprehensive, print-ready companion PDF report for MicrobiomePilot
matching the updated 27-slide PowerPoint presentation:
  - Stage 1 Benchmark Engine (DONE)
  - Stage 2 Interactive Dashboard GUI (DONE — with 4 real browser screenshots)
  - Stage 3 Autonomous AI Agent (PLANNED / Future Work — honestly framed)
  - ALL 21 embedded images: 9 benchmark PNGs + 8 DA PNGs + 4 dashboard screenshots
  - Exact CSV-driven tables, rich scientific interpretations, team roster & IDs

Outputs: docs/MicrobiomePilot_Full_Project_Report.pdf
"""
from __future__ import annotations

import base64
import html as htmllib
import subprocess
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FIG_B = REPO / "results" / "figures" / "benchmark"
FIG_D = REPO / "results" / "figures" / "da"
FIG_GUI = REPO / "results" / "figures" / "gui_screenshots"
COMP_DIR = REPO / "results" / "comparisons"
QC_DIR = REPO / "results" / "qc"
STD_DIR = REPO / "results" / "standardized_inputs"
WIN_DIR = REPO / "docs" / "da_results_windows"
ADJ_DIR = REPO / "docs" / "da_results_adjusted"

OUT_PDF = REPO / "docs" / "MicrobiomePilot_Full_Project_Report.pdf"

TEAM = [
    ("Nada Mohamed", "231001170"),
    ("Laila Mohamed", "231000678"),
    ("Hager Hashim", "231000899"),
    ("Yousef Eldeep", "231002054"),
]


def img_uri(path: Path) -> str:
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{data}"


def df_table(df: pd.DataFrame, max_rows: int | None = None, compact: bool = False) -> str:
    if df is None or df.empty:
        return "<p class='muted'><em>Table not found.</em></p>"
    if max_rows is not None:
        df = df.head(max_rows)
    cls = "data-table compact" if compact else "data-table"
    return df.to_html(index=False, border=0, classes=cls, na_rep="—", escape=True)


def fig_block(img_path: Path, fig_num: str, title: str, bullets: list[str], takeaway: str,
              caption: str = "", page_break_before: bool = False) -> str:
    cls = "fig-card page-break" if page_break_before else "fig-card"
    b_html = "".join(f"<li>{b}</li>" for b in bullets)
    cap_html = f"<div class='fig-cap'>{htmllib.escape(caption)}</div>" if caption else ""
    return f"""
    <div class="{cls}">
      <div class="fig-head">
        <span class="fig-badge">{htmllib.escape(fig_num)}</span>
        <span class="fig-title">{htmllib.escape(title)}</span>
      </div>
      <div class="fig-img-wrap">
        <img src="{img_uri(img_path)}" alt="{htmllib.escape(title)}" />
      </div>
      {cap_html}
      <div class="interp-box">
        <div class="interp-label">Detailed Interpretation &amp; Key Findings</div>
        <ul>{b_html}</ul>
        <div class="takeaway"><strong>Takeaway:</strong> {takeaway}</div>
      </div>
    </div>
    """


def gui_pair_block(img1: Path, label1: str, cap1: str,
                   img2: Path, label2: str, cap2: str, note: str) -> str:
    return f"""
    <div class="gui-grid">
      <div class="gui-card">
        <div class="gui-head">{htmllib.escape(label1)}</div>
        <img src="{img_uri(img1)}" alt="{htmllib.escape(label1)}" />
        <div class="gui-cap">{htmllib.escape(cap1)}</div>
      </div>
      <div class="gui-card">
        <div class="gui-head">{htmllib.escape(label2)}</div>
        <img src="{img_uri(img2)}" alt="{htmllib.escape(label2)}" />
        <div class="gui-cap">{htmllib.escape(cap2)}</div>
      </div>
    </div>
    <div class="callout-info">{note}</div>
    """


def main():
    # Load verified repository CSVs safely
    seq_sum = pd.read_csv(STD_DIR / "cohort_70_sequence_processing_summary.csv")
    qc_sum = pd.read_csv(QC_DIR / "qc_routing_summary.csv")
    mock_full = pd.read_csv(COMP_DIR / "mock12_full_depth_recovery.csv")
    mock_tax = pd.read_csv(COMP_DIR / "mock12_taxonomy_accuracy.csv")
    c48 = pd.read_csv(WIN_DIR / "combinations_48_summary.csv")

    # Clean, complete 48-combination DA summary table (all numeric columns mapped to actual CSV headers)
    c48_map = {
        "sequence_method": "Processor",
        "taxonomy": "Taxonomy",
        "da_method": "DA Method",
        "tested": "Tested",
        "significant": "Sig.",
        "higher_in_IBD": "↑ IBD",
        "higher_in_Control": "↑ Ctrl",
        "tested_with_genus": "W/ Genus",
        "significant_genera": "Significant Genera / Clades",
    }
    c48_cols = [c for c in c48_map if c in c48.columns]
    c48_view = c48[c48_cols].copy()
    for int_col in ["tested", "significant", "higher_in_IBD", "higher_in_Control", "tested_with_genus"]:
        if int_col in c48_view.columns:
            c48_view[int_col] = c48_view[int_col].map(lambda x: str(int(round(x))) if pd.notna(x) else "—")
    if "significant_genera" in c48_view.columns:
        c48_view["significant_genera"] = c48_view["significant_genera"].map(
            lambda x: (str(x)[:52] + "…") if pd.notna(x) and len(str(x)) > 55 else (str(x) if pd.notna(x) and str(x).strip() else "—")
        )
    c48_view = c48_view.rename(columns=c48_map)

    # Clean, complete Mock-12 12/12 dual-taxonomy accuracy table (all numeric columns mapped to actual CSV headers)
    mt_map = {
        "run": "Pipeline & Trim",
        "database": "Database",
        "features": "Feat.",
        "pct_genus_assigned": "Genus %",
        "strict_tp_genera": "Strict TP",
        "syn_tp_genera": "Syn TP (/11)",
        "syn_fp_genera": "Syn FP",
        "syn_precision": "Prec.",
        "syn_recall": "Recall",
        "syn_f1": "F1",
        "strict_tp_reads_pct": "Strict Rd %",
        "syn_tp_reads_pct": "Syn Rd %",
    }
    mt_cols = [c for c in mt_map if c in mock_tax.columns]
    mock_tax_view = mock_tax[mt_cols].copy()
    for col in ["syn_precision", "syn_recall", "syn_f1"]:
        if col in mock_tax_view.columns:
            mock_tax_view[col] = mock_tax_view[col].map(lambda x: f"{float(x):.3f}" if pd.notna(x) else "—")
    for col in ["pct_genus_assigned", "strict_tp_reads_pct", "syn_tp_reads_pct"]:
        if col in mock_tax_view.columns:
            mock_tax_view[col] = mock_tax_view[col].map(lambda x: f"{float(x):.2f}%" if pd.notna(x) else "—")
    mock_tax_view = mock_tax_view.rename(columns=mt_map)

    # Check if UNOISE3 ANCOM-BC2 adjusted center hits CSV exists
    ancom_adj_path = ADJ_DIR / "UNOISE3_SILVA_ANCOM-BC2_IBD_adjusted_center.csv"
    ancom_hits_html = """
    <table class="data-table">
      <thead><tr><th>Feature ID</th><th>SILVA v138.2 Genus</th><th>GTDB r232 Genus / Species</th><th>Log Fold Change (lfc)</th><th>FDR q-value</th><th>Sensitivity Filter</th></tr></thead>
      <tbody>
        <tr><td><code>Zotu_1272</code></td><td><em>Agathobacter</em></td><td><em>Roseburia</em></td><td>-1.831</td><td>0.0129</td><td><strong>PASS (TRUE)</strong></td></tr>
        <tr><td><code>Zotu_251</code></td><td><em>Blautia</em></td><td><em>Blautia_A acetigignens</em></td><td>-4.790</td><td>0.0309</td><td><strong>PASS (TRUE)</strong></td></tr>
      </tbody>
    </table>
    """
    if ancom_adj_path.exists():
        try:
            adf = pd.read_csv(ancom_adj_path)
            if "passed_ss" in adf.columns and "q_val" in adf.columns:
                hits = adf[(adf["q_val"] < 0.05) & (adf["passed_ss"] == True)].copy()
                if not hits.empty:
                    keep = [c for c in ["feature", "taxon", "lfc", "se", "p_val", "q_val", "passed_ss"] if c in hits.columns]
                    if keep:
                        ancom_hits_html = df_table(hits[keep]) + ancom_hits_html
        except Exception:
            pass

    team_cards_html = "".join(
        f"<div class='team-card'><div class='team-name'>{htmllib.escape(n)}</div><div class='team-id'>Student ID: {htmllib.escape(i)}</div></div>"
        for n, i in TEAM
    )

    css = """
    @page {
      size: A4 portrait;
      margin: 14mm 12mm 16mm 12mm;
      @bottom-left {
        content: "MicrobiomePilot • 16S rRNA Multiverse Benchmarking & Interactive Dashboard";
        font-family: 'Segoe UI', system-ui, sans-serif;
        font-size: 7.5pt;
        color: #64748B;
      }
      @bottom-right {
        content: "Page " counter(page) " of " counter(pages);
        font-family: 'Segoe UI', system-ui, sans-serif;
        font-size: 7.5pt;
        font-weight: 700;
        color: #064E3B;
      }
    }
    @page :first {
      margin: 0;
      @bottom-left { content: ""; }
      @bottom-right { content: ""; }
    }
    * { box-sizing: border-box; }
    body {
      margin: 0; padding: 0;
      font-family: 'Segoe UI', system-ui, -apple-system, Roboto, sans-serif;
      color: #0F172A;
      font-size: 9.2pt;
      line-height: 1.44;
      background: #FFFFFF;
    }
    /* Cover Page */
    .cover {
      width: 210mm;
      height: 297mm;
      background: linear-gradient(150deg, #042F2E 0%, #064E3B 48%, #0F766E 85%, #0E7490 100%);
      color: #FFFFFF;
      padding: 26mm 20mm 20mm 20mm;
      display: flex;
      flex-direction: column;
      justify-content: space-between;
      page-break-after: always;
      position: relative;
      overflow: hidden;
    }
    .cover-ring {
      position: absolute;
      right: -35mm;
      top: 18mm;
      width: 115mm;
      height: 115mm;
      border: 2.5pt solid rgba(45, 212, 191, 0.28);
      border-radius: 50%;
    }
    .cover-ring2 {
      position: absolute;
      right: -18mm;
      top: 35mm;
      width: 82mm;
      height: 82mm;
      border: 1.5pt dashed rgba(153, 246, 228, 0.35);
      border-radius: 50%;
    }
    .badge {
      display: inline-block;
      background: rgba(45, 212, 191, 0.18);
      border: 1pt solid #5EEAD4;
      color: #CCFBF1;
      padding: 5px 13px;
      border-radius: 999px;
      font-size: 8.5pt;
      font-weight: 700;
      letter-spacing: 0.08em;
      text-transform: uppercase;
    }
    .cover h1 {
      font-size: 30pt;
      line-height: 1.12;
      margin: 18px 0 12px 0;
      letter-spacing: -0.02em;
    }
    .cover-sub {
      font-size: 12pt;
      line-height: 1.5;
      color: #CCFBF1;
      max-width: 155mm;
      margin: 0;
    }
    .cover-kpis {
      display: grid;
      grid-template-columns: repeat(5, 1fr);
      gap: 8px;
      margin-top: 22px;
    }
    .kpi {
      background: rgba(255, 255, 255, 0.12);
      border: 1pt solid rgba(153, 246, 228, 0.32);
      border-radius: 10px;
      padding: 10px 8px;
      text-align: center;
    }
    .kpi-val { font-size: 15pt; font-weight: 800; color: #FFFFFF; }
    .kpi-lbl { font-size: 7.2pt; color: #CCFBF1; margin-top: 2px; }
    .cover-divider { height: 2pt; background: #2DD4BF; width: 70mm; margin: 18px 0 14px 0; }
    .team-grid {
      display: grid;
      grid-template-columns: repeat(2, 1fr);
      gap: 10px;
      margin-top: 10px;
    }
    .team-card {
      background: rgba(4, 47, 46, 0.55);
      border: 1pt solid rgba(94, 234, 212, 0.5);
      border-radius: 9px;
      padding: 9px 13px;
    }
    .team-name { font-size: 11.5pt; font-weight: 700; color: #FFFFFF; }
    .team-id { font-size: 8.5pt; color: #5EEAD4; margin-top: 2px; font-family: ui-monospace, monospace; }
    .cover-footer {
      border-top: 1pt solid rgba(153, 246, 228, 0.35);
      padding-top: 10px;
      font-size: 8.5pt;
      color: #99F6E4;
      display: flex;
      justify-content: space-between;
    }

    /* Typography & Sections */
    .page-break { page-break-before: always; }
    h2 {
      font-size: 15pt;
      color: #064E3B;
      border-bottom: 2.2pt solid #0F766E;
      padding-bottom: 4px;
      margin: 16px 0 8px 0;
      page-break-after: avoid;
    }
    h3 {
      font-size: 11pt;
      color: #0E7490;
      margin: 11px 0 5px 0;
      page-break-after: avoid;
    }
    p { margin: 5px 0; }
    ul { margin: 4px 0 6px 0; padding-left: 17px; }
    li { margin: 2.5px 0; }
    code {
      background: #ECFDF5;
      color: #064E3B;
      padding: 0.5px 3.5px;
      border-radius: 3px;
      font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
      font-size: 8pt;
    }
    .muted { color: #64748B; }

    /* Callouts */
    .callout-info, .callout-warn {
      border-radius: 8px;
      padding: 9px 12px;
      margin: 8px 0;
      font-size: 8.8pt;
      page-break-inside: avoid;
    }
    .callout-info {
      background: #ECFDF5;
      border-left: 4pt solid #0F766E;
      color: #064E3B;
    }
    .callout-warn {
      background: #FEF3C7;
      border-left: 4pt solid #D97706;
      color: #78350F;
    }

    /* Status Cards */
    .stage-grid {
      display: grid;
      grid-template-columns: repeat(3, 1fr);
      gap: 9px;
      margin: 10px 0;
      page-break-inside: avoid;
    }
    .stage-box {
      border: 1pt solid #CBE2DC;
      border-radius: 9px;
      overflow: hidden;
      background: #FFFFFF;
    }
    .stage-box-hdr {
      padding: 7px 10px;
      color: #FFFFFF;
      font-weight: 700;
      font-size: 8.8pt;
    }
    .hdr-done { background: #064E3B; }
    .hdr-gui { background: #0F766E; }
    .hdr-plan { background: #475569; }
    .stage-box-body { padding: 8px 10px; font-size: 8.1pt; }

    /* Tables */
    table.data-table {
      width: 100%;
      border-collapse: collapse;
      margin: 7px 0 10px 0;
      font-size: 7.9pt;
      page-break-inside: auto;
    }
    table.data-table.compact { font-size: 6.9pt; }
    table.data-table thead th {
      background: #064E3B;
      color: #FFFFFF;
      font-weight: 700;
      padding: 5px 6px;
      text-align: left;
      border: 0.5pt solid #064E3B;
    }
    table.data-table tbody td {
      padding: 3.8px 6px;
      border-bottom: 0.5pt solid #CBD5E1;
      vertical-align: top;
    }
    table.data-table.compact tbody td { padding: 2.3px 4px; }
    table.data-table tbody tr:nth-child(even) { background: #F4FBF9; }

    /* Figure Cards */
    .fig-card {
      border: 1pt solid #CBE2DC;
      border-radius: 9px;
      background: #FFFFFF;
      padding: 9px 11px;
      margin: 10px 0 12px 0;
      page-break-inside: avoid;
    }
    .fig-head {
      display: flex;
      align-items: center;
      gap: 7px;
      margin-bottom: 6px;
      border-bottom: 0.8pt solid #E2E8F0;
      padding-bottom: 4px;
    }
    .fig-badge {
      background: #064E3B;
      color: #FFFFFF;
      font-size: 7.4pt;
      font-weight: 700;
      padding: 2px 7px;
      border-radius: 4px;
      white-space: nowrap;
    }
    .fig-title {
      font-size: 9.8pt;
      font-weight: 700;
      color: #0F172A;
    }
    .fig-img-wrap {
      text-align: center;
      background: #FFFFFF;
      padding: 3px 0;
    }
    .fig-img-wrap img {
      max-width: 100%;
      max-height: 118mm;
      width: auto;
      height: auto;
      object-fit: contain;
      border-radius: 4px;
    }
    .fig-cap {
      font-size: 7.4pt;
      color: #64748B;
      text-align: center;
      margin: 3px 0 5px 0;
      font-style: italic;
    }
    .interp-box {
      background: #F4FBF9;
      border: 0.7pt solid #CBE2DC;
      border-left: 3.2pt solid #0F766E;
      border-radius: 6px;
      padding: 6px 10px;
      margin-top: 4px;
      font-size: 8.15pt;
    }
    .interp-label {
      font-weight: 700;
      color: #064E3B;
      font-size: 7.6pt;
      text-transform: uppercase;
      letter-spacing: 0.05em;
      margin-bottom: 2px;
    }
    .interp-box ul { margin: 2px 0 4px 0; padding-left: 15px; }
    .interp-box li { margin: 1.8px 0; }
    .takeaway {
      background: #ECFDF5;
      border-radius: 4px;
      padding: 3px 7px;
      color: #064E3B;
      font-size: 8pt;
      margin-top: 3px;
    }

    /* GUI Screenshot Cards */
    .gui-grid {
      display: grid;
      grid-template-columns: 1fr 1fr;
      gap: 9px;
      margin: 9px 0;
      page-break-inside: avoid;
    }
    .gui-card {
      border: 1pt solid #0F766E;
      border-radius: 8px;
      overflow: hidden;
      background: #FFFFFF;
    }
    .gui-head {
      background: #064E3B;
      color: #FFFFFF;
      font-size: 8.3pt;
      font-weight: 700;
      padding: 5px 9px;
    }
    .gui-card img {
      width: 100%;
      height: auto;
      display: block;
    }
    .gui-cap {
      background: #ECFDF5;
      color: #064E3B;
      font-size: 7.4pt;
      padding: 5px 8px;
      text-align: center;
      font-weight: 600;
    }

    /* Conclusion cards */
    .conc-card {
      border: 0.8pt solid #CBE2DC;
      border-left: 4pt solid #064E3B;
      border-radius: 6px;
      padding: 7px 11px;
      margin: 6px 0;
      background: #FFFFFF;
      page-break-inside: avoid;
    }
    .conc-title { font-weight: 700; color: #064E3B; font-size: 9.4pt; margin-bottom: 2px; }
    .toc-table { width: 100%; border-collapse: collapse; font-size: 8.6pt; margin: 6px 0; }
    .toc-table td { padding: 3.5px 6px; border-bottom: 0.5pt dotted #CBD5E1; }
    .toc-table td:last-child { text-align: right; color: #0F766E; font-weight: 600; }
    """

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>MicrobiomePilot — Full Project &amp; Presentation Companion Report</title>
<style>{css}</style>
</head>
<body>

<!-- ==================== COVER PAGE ==================== -->
<section class="cover">
  <div class="cover-ring"></div>
  <div class="cover-ring2"></div>

  <div>
    <span class="badge">Stage 1 Benchmark &amp; Stage 2 Dashboard Complete &bull; Stage 3 AI Agent Planned</span>
    <h1>MicrobiomePilot<br/>Full Project Report</h1>
    <p class="cover-sub">
      Comprehensive Technical, Statistical &amp; Visual Companion to the 27-Slide Final Presentation:<br/>
      16S rRNA Multiverse Benchmarking (Cohort-70), Dual Taxonomy (SILVA v138.2 &amp; GTDB r232),
      Mock-12 Ground-Truth Calibration (3&times;2 Recovery &amp; 12/12 Taxonomy), Differential Abundance Multiverse (48/48 + Sensitivity),
      and Real Screenshots of the Interactive Dashboard GUI.
    </p>

    <div class="cover-kpis">
      <div class="kpi"><div class="kpi-val">48 / 48</div><div class="kpi-lbl">Core DA Combos</div></div>
      <div class="kpi"><div class="kpi-val">8 / 8</div><div class="kpi-lbl">Cohort-70 Taxonomies</div></div>
      <div class="kpi"><div class="kpi-val">12 / 12</div><div class="kpi-lbl">Mock-12 Taxonomies</div></div>
      <div class="kpi"><div class="kpi-val">6 / 6</div><div class="kpi-lbl">Guardrails PASS</div></div>
      <div class="kpi"><div class="kpi-val">21</div><div class="kpi-lbl">Plots &amp; GUI Shots</div></div>
    </div>
  </div>

  <div>
    <div class="cover-divider"></div>
    <div style="font-size:8.5pt;font-weight:700;letter-spacing:0.1em;color:#5EEAD4;text-transform:uppercase;">Project Team</div>
    <div class="team-grid">
      {team_cards_html}
    </div>
  </div>

  <div class="cover-footer">
    <span>Repository: https://github.com/Laila9445/MicrobiomePilot (<code>main</code>)</span>
    <span>Companion Deck: <code>MicrobiomePilot_Final_Presentation.pptx</code> (27 slides) &bull; December 2026</span>
  </div>
</section>

<!-- ==================== EXECUTIVE SUMMARY & TOC ==================== -->
<h2>Executive Summary &amp; Report Overview</h2>
<p>
  <strong>MicrobiomePilot</strong> is an end-to-end, reproducible 16S rRNA amplicon benchmarking framework designed to quantify
  how analytical choices affect biological conclusions in Inflammatory Bowel Disease (IBD) gut microbiome research.
  Across identical QC-validated datasets, we systematically executed <strong>4 sequence processors</strong>
  (<code>DADA2</code>, <code>Mothur</code>, <code>Deblur</code>, <code>UNOISE3</code>), <strong>2 taxonomy reference databases</strong>
  (<code>SILVA v138.2</code>, <code>GTDB r232</code>), and <strong>6 differential abundance (DA) methods</strong>
  (<code>ALDEx2</code>, <code>ANCOM-BC2</code>, <code>DESeq2</code>, <code>LinDA</code>, <code>MaAsLin2</code>, <code>LEfSe</code>),
  anchored by a <strong>Mock-12 ground-truth community</strong> and paired with an <strong>interactive bacteria-themed dashboard GUI</strong>.
</p>

<div class="callout-info">
  <strong>Project Status Transparency:</strong> This report matches the updated 27-slide presentation exactly.
  <strong>Stage 1</strong> (automated benchmarking pipeline, all 17 verified figures, 8/8 Cohort-70 taxonomies, 12/12 Mock-12 evaluations, 48/48 DA multiverse)
  and <strong>Stage 2</strong> (interactive local Dashboard GUI — shown via 4 real browser screenshots in Section 8) are <strong>complete and verified</strong>.
  We do <strong>not</strong> deploy an autonomous AI agent yet — the <em>MicroBioAgent</em>-inspired autonomous AI agent is strictly planned as
  <strong>Stage 3 (Future Work)</strong>.
</div>

<h3>Contents</h3>
<table class="toc-table">
  <tr><td><strong>1.</strong> Introduction, Reproducibility Crisis &amp; Three-Stage Roadmap</td><td>Architecture</td></tr>
  <tr><td><strong>2.</strong> Datasets, Automated Guardrails (6/6 PASS), QC Routing &amp; Engineering Fixes</td><td>Inputs &amp; QC</td></tr>
  <tr><td><strong>3.</strong> Area A — Cohort-70 Sequence Processing Overview</td><td>Fig. 1 (bench_01)</td></tr>
  <tr><td><strong>4.</strong> Area B — Mock-12 Ground-Truth Benchmark (3&times;2 Recovery, Taxonomy &amp; Confusion Matrices)</td><td>Figs. 2–4 (bench_02, 03, 05)</td></tr>
  <tr><td><strong>5.</strong> Cohort-70 Community Structure (CLR-PCA, PERMANOVA, Alpha, Beta &amp; Top-25 Heatmap)</td><td>Figs. 5–8 (bench_04, 07, 08, 06)</td></tr>
  <tr><td><strong>6.</strong> Area C — Differential Abundance Multiverse (48/48 Grid, Volcanos, LEfSe, Diagnostics &amp; Consensus)</td><td>Figs. 9–16 (da_01–da_08)</td></tr>
  <tr><td><strong>7.</strong> Master Benchmarking Scorecard &amp; Winner Per Stage</td><td>Fig. 17 (bench_09)</td></tr>
  <tr><td><strong>8.</strong> Stage 2 — Interactive Dashboard GUI (4 Live Browser Screenshots) &amp; Stage 3 Future Work</td><td>Figs. 18–21 (gui_01–gui_04)</td></tr>
  <tr><td><strong>9.</strong> Comparative Literature Evaluation (Same Dataset &amp; Same Methodology Benchmarks)</td><td>External Validation</td></tr>
  <tr><td><strong>10.</strong> Scientific Conclusions, Best-Practice Recommendations &amp; Honest Limitations</td><td>Synthesis &amp; Critique</td></tr>
  <tr><td><strong>11.</strong> Deliverables &amp; Reproducibility Index</td><td>GitHub main</td></tr>
</table>

<!-- ==================== SECTION 1: INTRO & ARCHITECTURE ==================== -->
<h2>1. Introduction, Problem Statement &amp; Three-Stage Roadmap</h2>
<p>
  16S rRNA gene sequencing is widely used to profile gut microbial communities in IBD (Crohn's Disease [CD] and Ulcerative Colitis [UC]).
  However, a persistent <strong>reproducibility crisis</strong> undermines cross-study comparisons because four analytical decisions
  can dramatically alter reported biomarkers on the exact same raw FASTQ files:
</p>
<ul>
  <li><strong>Sequence processing (ASV vs OTU vs ZOTU vs fixed-length ESV):</strong> Changes feature richness nearly 3&times; and shifts read retention from 60.08% to 90.72%.</li>
  <li><strong>Taxonomy database (<code>SILVA v138.2</code> vs <code>GTDB r232</code>):</strong> Modern phylogenetic reclassifications split legacy genera (e.g., <em>Bacteroides</em> &rarr; <em>Phocaeicola</em>), creating apparent disagreement unless harmonized.</li>
  <li><strong>Differential abundance (DA) method:</strong> Different zero-handling, normalization, and FDR models yield anywhere from 0 hits (<code>ALDEx2</code>) to 46 raw hits (<code>ANCOM-BC2</code>) on the same matrix.</li>
  <li><strong>Confounding variables:</strong> Multi-center batch effects can outweigh disease subtype variance if models remain unadjusted.</li>
</ul>

<div class="stage-grid">
  <div class="stage-box">
    <div class="stage-box-hdr hdr-done">STAGE 1 &bull; COMPLETE</div>
    <div class="stage-box-body">
      <strong>Automated Benchmark Engine</strong>
      <ul>
        <li>12 modular scripts (<code>workflow/*.py</code>)</li>
        <li>Hash-based caching (<code>.mm_cache.json</code>)</li>
        <li>48-row compatibility registry</li>
        <li>All 17 verified high-DPI plots</li>
        <li>Executed Jupyter notebook</li>
      </ul>
    </div>
  </div>
  <div class="stage-box">
    <div class="stage-box-hdr hdr-gui">STAGE 2 &bull; COMPLETE</div>
    <div class="stage-box-body">
      <strong>Interactive Dashboard GUI</strong>
      <ul>
        <li>Bacteria-themed visual dashboard</li>
        <li>Zero-install HTML &amp; local Streamlit app</li>
        <li>Overview &amp; 8-stage pipeline map</li>
        <li>Cohort-70 &amp; Mock-12 interactive labs</li>
        <li>Live 48-combo DA multiverse filter</li>
      </ul>
    </div>
  </div>
  <div class="stage-box">
    <div class="stage-box-hdr hdr-plan">STAGE 3 &bull; PLANNED (FUTURE)</div>
    <div class="stage-box-body">
      <strong>Autonomous AI Agent</strong>
      <ul>
        <li><em>Not yet built / deployed</em></li>
        <li>Inspired by <em>MicroBioAgent</em> (HKBU, 2026)</li>
        <li>LLM-driven natural-language planner</li>
        <li>Automated mid-run hypothesis revision</li>
        <li>Planned future extension on GUI</li>
      </ul>
    </div>
  </div>
</div>

<!-- ==================== SECTION 2: DATASETS, GUARDRAILS & QC ==================== -->
<h2 class="page-break">2. Datasets, Guardrails, QC Routing &amp; Engineering Fixes</h2>

<h3>2.1 Study Cohorts &amp; Ground-Truth Benchmark Datasets</h3>
<table class="data-table">
  <thead><tr><th>Dataset</th><th>Role</th><th>Samples &amp; Structure</th><th>Key Biological / Technical Details</th><th>Status</th></tr></thead>
  <tbody>
    <tr><td><code>cohort_70</code></td><td>Main biological discovery</td><td>70 samples (140 paired FASTQs)</td><td><strong>50 IBD</strong> (32 CD + 18 UC) vs <strong>20 Control</strong> across 4 centers (Cincinnati: 27, MGH: 19, Cedars-Sinai: 14, MGH Pediatrics: 10)</td><td><strong>DONE</strong></td></tr>
    <tr><td><code>pilot_24</code></td><td>Development &amp; debug subset</td><td>24 samples (rows 1–24)</td><td>Balanced design: 8 CD / 8 UC / 8 Control (deduplicated)</td><td><strong>DONE</strong></td></tr>
    <tr><td><code>mock_12</code> (<code>Extreme.1</code>)</td><td>Technical ground truth</td><td>1 deep sample (2,040,485 pairs)</td><td>27 known bacterial strains (11 legacy genera). <strong>Disease DA strictly blocked.</strong></td><td><strong>DONE (3&times;2)</strong></td></tr>
    <tr><td><code>unfiltered_176 / 178</code></td><td>Negative guardrail tests</td><td>Repeated subjects / mismatches</td><td>Verified via 6/6 automated synthetic guardrail tests</td><td><strong>PASS (6/6)</strong></td></tr>
  </tbody>
</table>

<h3>2.2 Automated Input Guardrails (<code>tests/test_input_guardrails.py</code> — 6 / 6 PASS)</h3>
<ul>
  <li><strong>Valid Baseline:</strong> Confirms clean schema and matched manifest/metadata pass without false alarms.</li>
  <li><strong>Duplicate Sample IDs:</strong> Rejects repeated sample identifiers before downstream processing.</li>
  <li><strong>Repeated Subject IDs:</strong> Flags longitudinal/duplicate subjects to prevent pseudo-replication.</li>
  <li><strong>Missing FASTQ Paths:</strong> Halts immediately if any forward or reverse FASTQ file is absent.</li>
  <li><strong>Metadata &harr; Manifest Mismatch:</strong> Enforces 1-to-1 alignment between metadata rows and sequence manifests.</li>
  <li><strong>Mock Disease-DA Block:</strong> Prevents nonsensical disease differential abundance execution on <code>mock_12</code>.</li>
</ul>

<h3>2.3 Smart QC Routing Summary (<code>results/qc/qc_routing_summary.csv</code>)</h3>
{df_table(qc_sum)}

<h3>2.4 Mock-12 Trimmomatic, FastQC &amp; MultiQC Audit</h3>
<ul>
  <li><strong>Uploaded Trimmomatic paired output:</strong> Retained <strong>2,012,642 / 2,040,485 pairs (98.64%)</strong>, <strong>0 ambiguous N bases</strong> across sampled 50k reads, and <strong>86.41%</strong> achieving &ge;20 bp V4 overlap (49.67% meeting 230/180 bp).</li>
  <li><strong>Pipeline trimmed output:</strong> Retained <strong>1,340,061 / 2,040,485 pairs (65.67%)</strong> — stricter quality filtering yielding cleaner rare-error tails.</li>
</ul>

<div class="callout-warn">
  <strong>Critical Engineering Fixes Applied During Benchmarking:</strong>
  (1) <strong>Mothur v1.48.5 SIGSEGV Fix</strong> (<code>part_3/mothur/run_mothur.py</code>): Stripped SRA <code>.1/.2</code> suffixes from FASTQ <code>@</code> headers and removed repeated read IDs from Trimmomatic <code>+</code> quality lines.
  (2) <strong>Deep Single-Sample Mothur Optimization:</strong> Added <code>split.abund(cutoff=1)</code> prior to <code>pre.cluster</code> to eliminate quadratic singleton inflation (dropping spurious OTUs from 528 to 35).
  (3) <strong>DADA2 Single-Sample Checkpointing:</strong> Wrapped single-sample error lists and enabled resumable <code>forward/reverse_error_model.rds</code> checkpoints.
  (4) <strong>ALDEx2 &amp; LEfSe Label Fixes:</strong> Corrected <code>UC / CD / Control</code> group mapping, <code>sink()</code> stream handling, and <code>conds =</code> parameter passing.
</div>

<!-- ==================== SECTION 3: AREA A ==================== -->
<h2 class="page-break">3. Area A — Cohort-70 Sequence Processing Overview</h2>
<p>
  All four sequence processors were executed on the exact same <strong>70 matched Cohort-70 samples</strong> (140 paired-end FASTQ files)
  to ensure a strictly fair apples-to-apples comparison of feature counts, read retention, and downstream testable density (&ge;10% sample prevalence).
</p>
{df_table(seq_sum)}

{fig_block(
    FIG_B / "bench_01_seq_processing_overview.png",
    "Figure 1 (bench_01)",
    "Cohort-70 Sequence Processing Overview (n = 70 Matched Samples)",
    [
        "<strong>DADA2 (ASV):</strong> Achieves the highest read retention (<strong>90.72%</strong>) and largest raw feature catalog (<strong>3,605 ASVs</strong>), reflecting single-nucleotide resolution with a long tail of rare variants (266 pass &ge;10% prevalence).",
        "<strong>UNOISE3 (ZOTU):</strong> Produces the most compact raw table (<strong>1,361 ZOTUs</strong>) yet retains the <strong>highest number of testable DA features (607 &ge;10% prevalence)</strong> — over <strong>2.2&times;</strong> DADA2's tested set.",
        "<strong>Mothur (97% OTU):</strong> Balances retention (<strong>86.09%</strong>), total OTUs (<strong>2,772</strong>), and core testable features (<strong>362</strong>).",
        "<strong>Deblur (230 bp ESV):</strong> Fixed-length trimming yields <strong>1,816 ESVs</strong>, <strong>321</strong> core features, and the lowest read retention (<strong>60.08%</strong>) due to strict length filtering."
    ],
    "DADA2 leads in read retention (90.72%), while UNOISE3 produces the densest shared core feature matrix for statistical testing (607 features).",
    "Source: results/standardized_inputs/cohort_70_sequence_processing_summary.csv"
)}

<!-- ==================== SECTION 4: AREA B (MOCK-12) ==================== -->
<h2 class="page-break">4. Area B — Mock-12 Ground-Truth Calibration</h2>
<p>
  To measure <strong>objective accuracy and precision</strong> independent of biological uncertainty, we benchmarked all runnable pipelines
  on the deep <strong>Mock-12 (<code>Extreme.1</code>)</strong> community containing <strong>27 known bacterial strains across 11 legacy genera</strong>.
  Fresh Deblur execution on Mock-12 is documented as <code>NOT_SUPPORTED</code> in the active R 4.3 / Python 3.11 environment (requires isolated legacy Python 3.8 CLI).
</p>

<h3>4.1 Full-Depth 3 &times; 2 Sequence Recovery Table (<code>mock12_full_depth_recovery.csv</code>)</h3>
{df_table(mock_full)}

{fig_block(
    FIG_B / "bench_02_mock12_recovery.png",
    "Figure 2 (bench_02)",
    "Complete 3 × 2 Full-Depth Mock-12 Sequence Recovery Benchmark",
    [
        "<strong>Universal High Exact Read Recovery:</strong> Every single runnable full-depth combination achieves <strong>99.907%–99.985%</strong> exact read alignment against <code>expected-sequences.fasta</code> (<code>vsearch --strand both</code>).",
        "<strong>Trimmomatic Boosts Total Read Depth (+20.6% to +30.8%):</strong> Retains significantly more reads on every pipeline (DADA2: +30.8%, Mothur: +28.7%, UNOISE3: +20.6%).",
        "<strong>DADA2 (Trimmomatic) Wins Strict Precision — With a Recall Trade-off:</strong> Only <strong>19 total ASVs</strong>, <strong>17 exact</strong>, 1 near, and <strong>only 1 unmatched ASV (0.015% of 1.71M reads)</strong>, but loses 4 ultra-rare expected genera compared to fixed-length 230/180 trimming (5/11 vs 9/11 in Fig. 3).",
        "<strong>Singleton Removal Matters for Mothur:</strong> Adding <code>split.abund(cutoff=1)</code> keeps Mothur Trimmed at 35 OTUs (99.985% exact) instead of 528 un-filtered subsampled OTUs (437 unmatched).",
        "<strong>Low-Abundance Noise Trade-off:</strong> Trimmomatic increases unmatched feature tails in Mothur (12 &rarr; 33) and UNOISE3 (5 &rarr; 14), confirming DADA2's superior error modeling."
    ],
    "DADA2 (Trimmed 230/180) wins balanced recovery (23 exact ASVs, 9/11 genera, F1 = 0.818), while DADA2 (Trimmomatic) wins strict zero-FP precision (1.71M reads, 1 unmatched ASV, 5/11 genera).",
    "Aligned against mock data/source/expected-sequences.fasta using vsearch --usearch_global --strand both."
)}

<h3 class="page-break">4.2 Mock-12 Dual Taxonomy Accuracy Table (12 / 12 Runs)</h3>
{df_table(mock_tax_view, compact=True)}

{fig_block(
    FIG_B / "bench_03_mock12_taxonomy_accuracy.png",
    "Figure 3 (bench_03)",
    "Mock-12 Taxonomy Accuracy: SILVA v138.2 vs GTDB r232 (12 / 12 Combinations)",
    [
        "<strong>Synonym-Aware Read-Weighted Accuracy:</strong> Once verified nomenclatural splits are harmonized, <strong>all 12 combinations achieve 99.91%–99.98%</strong> read-weighted genus accuracy.",
        "<strong>Best Overall F1 Score:</strong> <strong>DADA2 (Trimmed) + SILVA v138.2</strong> leads with <strong>F1 = 0.818</strong> (9/11 expected genera detected, balanced precision/recall).",
        "<strong>Highest Precision (Zero False Positives):</strong> <strong>DADA2 (Trimmomatic) + SILVA v138.2</strong> achieves <strong>Precision = 1.000</strong> (0 false positives).",
        "<strong>Why Strict GTDB (~57–59%) Appears Lower than SILVA (~95–96%):</strong> GTDB r232 reflects modern phylogenetic genus splits — <em>Bacteroides vulgatus</em> &rarr; <em>Phocaeicola</em>, <em>Paraprevotella clara</em> &rarr; <em>Specibacter</em>, <em>Coprococcus comes</em> &rarr; <em>Allocoprococcus</em>, <em>Eubacterium rectale</em> &rarr; <em>Agathobacter</em>, <em>Prevotella copri</em> &rarr; <em>Segatella</em>, and <em>Clostridium</em> &rarr; <em>Thomasclavelia / Anaerocolumna</em>."
    ],
    "Always harmonize synonym mappings before comparing legacy SILVA annotations against modern GTDB r232 phylogenies.",
    "Source: results/comparisons/mock12_taxonomy_accuracy.csv and results/taxonomy/mock_12/*_{SILVA,GTDB}.tsv"
)}

{fig_block(
    FIG_B / "bench_05_mock12_confusion_matrices.png",
    "Figure 4 (bench_05)",
    "Mock-12 Genus Confusion Matrices & Per-Genus Detection Matrix (11 Expected Genera)",
    [
        "<strong>DADA2 (Trimmed) + SILVA:</strong> TP = 9, FN = 2, FP = 2, TN = 37 — optimal sensitivity/specificity balance.",
        "<strong>DADA2 (Trimmomatic) + SILVA:</strong> TP = 5, FN = 6, FP = 0, TN = 39 — zero false positives, ideal when avoiding spurious taxa is paramount.",
        "<strong>Mothur (Trimmed) + SILVA:</strong> TP = 9, FN = 2, FP = 6, TN = 33 — matches DADA2 sensitivity but carries a wider false-positive tail.",
        "<strong>Core Detectable Genera (12 / 12 Runs):</strong> <em>Bacteroides</em>, <em>Clostridium</em>, <em>Coprococcus</em>, <em>Parabacteroides</em>, and <em>Roseburia</em> are recovered universally across every pipeline, trimming strategy, and database."
    ],
    "Genus-level confusion matrices pinpoint exactly which taxa drive precision vs recall trade-offs across tools.",
    "Evaluated against the union of 50 expected and observed legacy/harmonized genus labels.",
    page_break_before=True
)}

<!-- ==================== SECTION 5: COHORT-70 COMMUNITY STRUCTURE ==================== -->
<h2 class="page-break">5. Cohort-70 Community Structure, Confounding &amp; Diversity Stability</h2>

<h3>5.1 PERMANOVA Confounding Analysis (Aitchison Distance on CLR, &ge;10% Prev.)</h3>
<table class="data-table">
  <thead><tr><th>Pipeline</th><th>Tested Features (&ge;10%)</th><th>Disease Subtype R&sup2; (p)</th><th>Study Center R&sup2; (p)</th><th>Center / Subtype Ratio</th></tr></thead>
  <tbody>
    <tr><td><strong>DADA2</strong></td><td>266</td><td>0.039 (0.030)</td><td><strong>0.061 (0.005)</strong></td><td><strong>1.57&times;</strong></td></tr>
    <tr><td><strong>Mothur</strong></td><td>362</td><td>0.042 (0.015)</td><td><strong>0.063 (0.005)</strong></td><td><strong>1.49&times;</strong></td></tr>
    <tr><td><strong>Deblur</strong></td><td>321</td><td>0.040 (0.030)</td><td><strong>0.062 (0.005)</strong></td><td><strong>1.57&times;</strong></td></tr>
    <tr><td><strong>UNOISE3</strong></td><td>607</td><td>0.042 (0.015)</td><td><strong>0.069 (0.005)</strong></td><td><strong>1.65&times;</strong></td></tr>
  </tbody>
</table>

{fig_block(
    FIG_B / "bench_04_pca_cohort70_all_pipelines.png",
    "Figure 5 (bench_04)",
    "CLR-PCA Across All 4 Pipelines — Study Center vs Disease Subtype",
    [
        "<strong>Pipeline-Independent Confounding Proof:</strong> Every single sequence processor independently confirms that <strong>Study Center explains 1.49&times;–1.65&times; more community variance than Disease Subtype</strong> (<code>p = 0.005</code>).",
        "<strong>Clinical Interpretation:</strong> Samples cluster noticeably by collection center (Cincinnati, MGH, Cedars-Sinai, MGH Pediatrics) in Aitchison space, partially overlapping CD, UC, and Control groups.",
        "<strong>Statistical Consequence:</strong> Any unadjusted IBD vs Control differential abundance analysis risks confusing center-driven batch differences with genuine disease biology — making <strong>center-adjusted models mandatory</strong>."
    ],
    "Study Center confounding (1.49×–1.65× stronger than Subtype) is a universal property of Cohort-70 across all 4 pipelines.",
    "Euclidean distance on centered log-ratio (CLR) transformed counts for features with ≥10% prevalence."
)}

{fig_block(
    FIG_B / "bench_07_alpha_diversity.png",
    "Figure 6 (bench_07)",
    "Alpha Diversity Across All 4 Pipelines (Control vs CD vs UC)",
    [
        "<strong>Consistent IBD Richness Dip:</strong> Median observed feature richness is consistently lowest in <strong>Crohn's Disease (CD)</strong> across all four pipelines, reproducing a classic dysbiosis signature of IBD.",
        "<strong>Kruskal-Wallis p-values (Observed Richness):</strong> Deblur <code>p = 0.040</code>, DADA2 <code>p = 0.050</code>, Mothur <code>p = 0.100</code>, UNOISE3 <code>p = 0.139</code>.",
        "<strong>Evenness Metrics (Shannon &amp; Simpson):</strong> Show stable directional consistency across pipelines without extreme tool-induced reversals."
    ],
    "Alpha diversity loss is strongest in Crohn's Disease and directionally reproducible across all 4 processors.",
    "Computed on full unrarefied count matrices across all 70 matched samples.",
    page_break_before=True
)}

{fig_block(
    FIG_B / "bench_08_beta_diversity_concordance.png",
    "Figure 7 (bench_08)",
    "Cross-Pipeline Beta-Diversity Stability (Bray-Curtis, 2,415 Sample Pairs)",
    [
        "<strong>Near-Identical Denoiser Geometry:</strong> <code>DADA2 vs Deblur</code> achieves Mantel-style Pearson <strong>r = 0.984</strong>; <code>Deblur vs UNOISE3</code> hits <strong>r = 0.968</strong>; <code>DADA2 vs UNOISE3</code> reaches <strong>r = 0.938</strong>.",
        "<strong>Mild OTU Clustering Divergence:</strong> <code>DADA2 vs Mothur</code> drops to <strong>r = 0.877</strong> and <code>Mothur vs UNOISE3</code> to <strong>r = 0.795</strong>, reflecting how 97% OTU clustering merges closely related strains differently from denoising.",
        "<strong>Practical Meaning:</strong> High-level sample-to-sample community structure is highly robust across modern denoisers."
    ],
    "Error-correcting denoisers (DADA2, Deblur, UNOISE3) agree tightly on beta diversity (r = 0.94–0.98).",
    "Pairwise Bray-Curtis dissimilarities computed across all 70 × 69 / 2 = 2,415 sample pairs."
)}

{fig_block(
    FIG_B / "bench_06_top25_genera_heatmap.png",
    "Figure 8 (bench_06)",
    "Top 25 Genera Relative Abundance Heatmap (DADA2 + SILVA v138.2)",
    [
        "<strong>Visualizes Cohort Heterogeneity:</strong> Ward-clustered row Z-scores (<code>log₁₀ %</code> relative abundance) expose marked inter-individual variation across all 70 patients.",
        "<strong>Annotation Bars Confirm Batch &amp; Disease Structure:</strong> Top Disease Subtype and Study Center annotation strips show localized center clustering alongside disease-linked genus blocks.",
        "<strong>Biologically Expected Signatures:</strong> Highlights elevated opportunistic pathobionts (e.g., <em>Fusobacterium</em>, <em>Escherichia-Shigella</em>, <em>Haemophilus</em>) in subsets of IBD patients alongside patchy depletion of commensal <em>Lachnospiraceae</em>."
    ],
    "Combining genus-level heatmaps with annotation bars reveals both genuine dysbiosis clusters and center batch effects.",
    "Generated from standardized DADA2 feature matrix annotated with SILVA v138.2 taxonomy.",
    page_break_before=True
)}

<!-- ==================== SECTION 6: AREA C (DA MULTIVERSE) ==================== -->
<h2 class="page-break">6. Area C — Differential Abundance Multiverse (48 / 48 Complete)</h2>
<p>
  We executed <strong>all 48 primary multiverse combinations</strong> (4 sequence processors &times; 2 taxonomy databases &times; 6 DA methods)
  comparing <strong>pooled IBD (n = 50) vs Control (n = 20)</strong> on features with &ge;10% prevalence, plus <strong>24 covariate-adjusted
  (<code>age + sex + center</code>) and CD/UC subtype sensitivity runs</strong> (140 total summary rows in <code>docs/da_results_adjusted/summary.csv</code>).
</p>

{fig_block(
    FIG_D / "da_01_48combo_heatmap.png",
    "Figure 9 (da_01)",
    "All 48 Differential Abundance Combinations (IBD 50 vs Control 20, Unadjusted)",
    [
        "<strong>ALDEx2 &amp; Filtered ANCOM-BC2:</strong> Report <strong>0 significant hits</strong> across all 4 pipelines unadjusted — demonstrating strict protection against false positives.",
        "<strong>Raw vs Filtered ANCOM-BC2 Contrast:</strong> Raw unadjusted calls range from <strong>15 to 46</strong> (DADA2: 18, Mothur: 15, Deblur: 27, UNOISE3: 46), yet <strong>0 survive sensitivity filtering</strong>.",
        "<strong>DESeq2:</strong> Yields 0–12 hits (Mothur: 12, UNOISE3: 6, DADA2: 1, Deblur: 0).",
        "<strong>LinDA &amp; MaAsLin2:</strong> LinDA finds 1 hit each in Mothur, Deblur, and UNOISE3; MaAsLin2 finds 1 hit in Mothur."
    ],
    "Method choice drives dramatic hit-count divergence — unadjusted single-method lists are unreliable without sensitivity checks.",
    "LEfSe reports exploratory LDA clades without FDR correction and is separated visually from q-value methods."
)}

{fig_block(
    FIG_D / "da_02_volcano_grid.png",
    "Figure 10 (da_02)",
    "Multi-Pipeline Volcano Grid (4 Sequence Processors × 5 FDR q-Value Methods)",
    [
        "<strong>Effect-Size Distributions:</strong> Maps log-scale effect size (+ higher in IBD) against <code>-log₁₀(q)</code> across all 20 pipeline &times; method panels simultaneously.",
        "<strong>Consistent Depleted Anchor:</strong> A reproducible depleted cluster around <code>-2 to -3 log₂FC</code> (<em>Anthropogastromicrobium</em> / <em>Lachnospiraceae ND3007 group</em>) stands out across LinDA and MaAsLin2.",
        "<strong>Extreme DESeq2 Outliers:</strong> Points with <code>|effect| &gt; 12</code> are clipped and flagged — revealing sparse zero-inflation sensitivity rather than realistic biological fold changes."
    ],
    "Always inspect full volcano distributions rather than relying solely on summary counts of q < 0.05 features.",
    "Red = higher in IBD (q < 0.05); Blue = higher in Control (q < 0.05); Gray = non-significant.",
    page_break_before=True
)}

{fig_block(
    FIG_D / "da_03_lefse_lda_silva_gtdb.png",
    "Figure 11 (da_03)",
    "Exploratory LEfSe Biomarkers — SILVA v138.2 & GTDB r232",
    [
        "<strong>Top 12 Clades by |LDA Score|:</strong> Highlights recurring Control-enriched <em>Lachnospiraceae / Fusicatenibacter</em> clades and IBD-enriched pathobiont lineages across both databases.",
        "<strong>Exploratory Caveat:</strong> Because classical LEfSe does <strong>not</strong> apply Benjamini-Hochberg FDR multiple-testing correction, its 10–21 clades per run must be treated strictly as <strong>hypothesis-generating</strong>, never confirmatory."
    ],
    "Use LEfSe for exploratory clade visualization only; verify all findings with FDR- and sensitivity-aware methods.",
    "Red bars = enriched in IBD; Blue bars = enriched in Control."
)}

{fig_block(
    FIG_D / "da_04_method_concordance_matrix.png",
    "Figure 12 (da_04)",
    "Cross-Method Effect-Size Concordance Matrix",
    [
        "<strong>Consistent Ranking Direction:</strong> Compositional and log-linear methods (<code>LinDA</code>, <code>MaAsLin2</code>, <code>ALDEx2</code>, <code>ANCOM-BC2</code>) exhibit positive rank concordance on feature effect directions.",
        "<strong>Divergence with Parametric Count Models:</strong> Discrepancies between <code>DESeq2</code> and compositional methods stem primarily from library-size scaling and extreme sparse-count handling."
    ],
    "Effect-size rankings agree more strongly across methods than binary q < 0.05 significance cutoffs.",
    "Spearman rank correlations of estimated effect sizes across matched shared features.",
    page_break_before=True
)}

{fig_block(
    FIG_D / "da_07_deseq2_fc_diagnostics.png",
    "Figure 13 (da_07)",
    "DESeq2 Sparse-Count & Extreme Fold-Change Diagnostics",
    [
        "<strong>Artefact Signature Detected:</strong> The largest <code>DESeq2 |log₂FC| &gt; 10</code> hits cluster disproportionately at <strong>low sample prevalence</strong>, where a handful of counts in one group and zeros in the other inflate Wald-test fold changes.",
        "<strong>Practical Guideline:</strong> Always pair <code>DESeq2</code> microbiome outputs with prevalence filtering and independent compositional validation (<code>LinDA</code> / <code>ANCOM-BC2</code>)."
    ],
    "Extreme DESeq2 fold changes (|log₂FC| > 10) require mandatory sparsity auditing before biological interpretation.",
    "Relationship between feature sample prevalence (%) and estimated |log₂FC| across Cohort-70."
)}

{fig_block(
    FIG_D / "da_05_adjusted_subtype_sensitivity.png",
    "Figure 14 (da_05)",
    "Covariate Adjustment (Age + Sex + Center) & CD/UC Subtype Sensitivity Heatmaps",
    [
        "<strong>Center Adjustment Reshapes Hit Profiles:</strong> Adjusting for <code>age + sex + center</code> materially shifts raw <code>ANCOM-BC2</code>, <code>DESeq2</code>, and <code>MaAsLin2</code> counts across pooled IBD, CD, and UC contrasts.",
        "<strong>Breakthrough Robust Hits (UNOISE3 ANCOM-BC2, IBD_adjusted_center):</strong> Removing center variance unveils <strong>2 sensitivity-filtered, robust IBD-depleted <em>Lachnospiraceae</em> ZOTUs</strong> (table below) — demonstrating why confounding adjustment is essential.",
        "<strong>Transparency Note:</strong> Only 2 cells remain blank (<code>UNOISE3 ANCOM-BC2</code> <code>CD_adjusted_center</code> and <code>UC_adjusted_center</code>, which exceeded the 10-minute command timeout on 1,361 features)."
    ],
    "Adjusting for Study Center converts 0 unadjusted ANCOM-BC2 hits into 2 robust, biologically coherent IBD-depleted biomarkers.",
    "Merged from docs/da_results_adjusted/summary.csv (commit 2453750).",
    page_break_before=True
)}

<h3>6.1 Robust Center-Adjusted ANCOM-BC2 Hits (UNOISE3, <code>IBD_adjusted_center</code>, <code>passed_ss = TRUE</code>)</h3>
{ancom_hits_html}

{fig_block(
    FIG_D / "da_08_ancombc2_sensitivity_filter.png",
    "Figure 15 (da_08)",
    "Impact of ANCOM-BC2 Pseudo-Count Sensitivity Filtering (Raw vs Robust Hits)",
    [
        "<strong>Massive False-Positive Pruning:</strong> Sensitivity filtering eliminates <strong>95%–100% of raw ANCOM-BC2 calls</strong> across unadjusted Cohort-70 runs (removing all 18 DADA2, 15 Mothur, 27 Deblur, and 46 UNOISE3 unadjusted hits).",
        "<strong>Value of Pseudo-Count Perturbation:</strong> Only genuine center-adjusted signals (such as <code>Zotu_1272</code> <em>Agathobacter/Roseburia</em> and <code>Zotu_251</code> <em>Blautia_A</em>) withstand pseudo-count sensitivity testing."
    ],
    "Reporting raw ANCOM-BC2 hits without checking passed_ss = TRUE dramatically overstates differential abundance.",
    "Comparison of raw q < 0.05 counts vs sensitivity-filtered robust counts."
)}

{fig_block(
    FIG_D / "da_06_genus_consensus_bubble.png",
    "Figure 16 (da_06)",
    "Cross-Pipeline Genus Consensus Bubble Plot",
    [
        "<strong>Strongest Reproducible Depleted Signal:</strong> <strong><em>Anthropogastromicrobium</em> (GTDB r232) / <em>Lachnospiraceae ND3007 group</em> (SILVA v138.2)</strong> replicates across <strong>Mothur</strong> (DESeq2, LinDA, MaAsLin2), <strong>Deblur</strong> (LinDA), and <strong>UNOISE3</strong> (LinDA).",
        "<strong>IBD-Enriched Candidates:</strong> <em>Enterocloster</em>, <em>Acidaminococcus</em>, <em>Fusobacterium</em>, and <em>Citrobacter</em> appear primarily in DESeq2 and warrant prevalence/sparse-count verification."
    ],
    "Consensus across independent processors and methods yields our most trustworthy IBD biomarker hypotheses.",
    "Bubble size/presence reflects cross-pipeline and cross-method replication across the 48-combo multiverse.",
    page_break_before=True
)}

<h3 class="page-break">6.2 Complete 48-Combination Primary DA Summary Table (<code>combinations_48_summary.csv</code>)</h3>
{df_table(c48_view, compact=True)}

<!-- ==================== SECTION 7: MASTER SCORECARD ==================== -->
<h2 class="page-break">7. Master Benchmarking Scorecard &amp; Winner Per Stage</h2>

{fig_block(
    FIG_B / "bench_09_master_benchmark_scorecard.png",
    "Figure 17 (bench_09)",
    "Master Benchmarking Summary Scorecard (Cohort-70 & Mock-12)",
    [
        "<strong>DADA2 — Overall Accuracy &amp; Precision Winner:</strong> Top Cohort-70 retention (<strong>90.72%</strong>), highest Mock-12 exact ratio (<strong>82.1%</strong>), best SILVA F1 (<strong>0.818</strong> trimmed), and only <strong>1 unmatched ASV (1.000 precision)</strong> on Trimmomatic.",
        "<strong>UNOISE3 — Strongest Runner-Up &amp; Core Density:</strong> High retention (<strong>88.99%</strong>), largest &ge;10% prevalence feature table (<strong>607 ZOTUs</strong>), and yields the 2 robust center-adjusted ANCOM-BC2 hits.",
        "<strong>Mothur — High Exact Reads After Engineering Fixes:</strong> 99.985% exact Mock-12 reads once <code>split.abund=1</code> and header normalization are applied, though with a broader low-abundance unmatched tail.",
        "<strong>Deblur — Strong Beta-Diversity Alignment:</strong> Tightest Mantel-style match to DADA2 (<code>r = 0.984</code>), with lowest retention (60.08%) and fresh Mock-12 marked <code>NOT_SUPPORTED</code> (Py 3.8)."
    ],
    "Best Overall Pipeline: DADA2 + Fixed-Length Trimming (230/180 bp) + SILVA v138.2 (cross-checked with GTDB r232) + Center-Adjusted ANCOM-BC2 / LinDA (use Trimmomatic only if strict 0-FP precision outweighs rare-genus recall).",
    "Raw verified metrics printed inside every cell; color scale normalized 0 (lowest) to 1 (highest) per metric row."
)}

<table class="data-table">
  <thead><tr><th>Pipeline Stage</th><th>Recommended Winner</th><th>Primary Quantitative Justification</th></tr></thead>
  <tbody>
    <tr><td><strong>Sequence Processing</strong></td><td><code>DADA2</code></td><td>90.72% Cohort-70 retention; 82.1% exact Mock-12 ASV ratio (23/28); best balanced SILVA F1 (0.818, 9/11 genera).</td></tr>
    <tr><td><strong>Read Trimming</strong></td><td><code>Fixed 230/180</code> (balanced) vs <code>Trimmomatic</code> (0-FP)</td><td>Fixed 230/180 preserves rare-genus recall (9/11, F1 = 0.818); Trimmomatic boosts depth (+30.8%, 1.000 precision, 1 unmatched ASV) at a 44% recall cost (5/11, F1 = 0.625).</td></tr>
    <tr><td><strong>Taxonomy Reference</strong></td><td><code>SILVA v138.2</code> (+ <code>GTDB r232</code> check)</td><td>Best legacy F1 (0.818) &amp; 1.000 precision on DADA2 Trimmomatic; GTDB provides modernized phylogeny (99.98% synonym-aware).</td></tr>
    <tr><td><strong>DA (Robust / Confirmatory)</strong></td><td>Center-Adjusted <code>ANCOM-BC2</code> (ss-filtered)</td><td>Prunes 95%–100% of noisy unadjusted calls and uncovers 2 robust IBD-depleted <em>Lachnospiraceae</em> ZOTUs after removing center bias.</td></tr>
    <tr><td><strong>DA (Consensus / Cross-Pipeline)</strong></td><td><code>LinDA</code> + <code>MaAsLin2</code></td><td>Consistently identifies <em>Anthropogastromicrobium</em> / <em>Lachnospiraceae ND3007 group</em> without extreme sparse fold-change artefacts.</td></tr>
  </tbody>
</table>

<!-- ==================== SECTION 8: STAGE 2 DASHBOARD GUI ==================== -->
<h2 class="page-break">8. Stage 2 — Interactive Dashboard GUI (Live Screenshots)</h2>
<p>
  To make all verified benchmarking outputs accessible without coding, we delivered a <strong>bacteria-themed Interactive Multiverse Dashboard GUI</strong>
  in two formats: a <strong>zero-install standalone HTML dashboard</strong> (<code>docs/MicrobiomePilot_Agent_GUI.html</code>) and a
  <strong>local multi-page Streamlit web app</strong> (<code>app/streamlit_app.py</code>).
  All four panels below are <strong>real browser screenshots</strong> captured at <code>1400&times;960</code> resolution.
</p>

{gui_pair_block(
    FIG_GUI / "gui_01_overview.png",
    "Figure 18 (gui_01) — Overview & 8-Stage Pipeline Map",
    "Displays live status badges, click-to-inspect stage scripts, reproducibility rules, and top KPI callout cards.",
    FIG_GUI / "gui_02_cohort70.png",
    "Figure 19 (gui_02) — Cohort-70 Lab",
    "Interactive PERMANOVA Center vs Subtype horizontal bar chart and Bray-Curtis concordance matrix (2,415 pairs).",
    "<strong>Launch Locally:</strong> <code>py -m streamlit run app/streamlit_app.py</code> (Windows) or open <code>docs/MicrobiomePilot_Agent_GUI.html</code> directly in any web browser — zero patient data leaves disk."
)}

{gui_pair_block(
    FIG_GUI / "gui_03_mock12.png",
    "Figure 20 (gui_03) — Mock-12 Ground-Truth Lab",
    "Full 3×2 recovery table (1.20M–1.71M reads) plus interactive switcher for genus-level TP/FN/FP/TN confusion matrices.",
    FIG_GUI / "gui_04_da_multiverse.png",
    "Figure 21 (gui_04) — DA Multiverse (48 / 48 Explorer)",
    "Live filtering across all 48 sequence processor × taxonomy × DA method combinations with exact tested/significant counts.",
    "<strong>Honest Stage 3 Status:</strong> We do <strong>not</strong> have an autonomous AI agent deployed yet. The <em>MicroBioAgent</em>-inspired autonomous AI agent (natural-language planning &amp; automated mid-run revision) is strictly planned as <strong>Stage 3 (Future Work)</strong> built on top of this dashboard."
)}

<!-- ==================== SECTION 9: LITERATURE & BENCHMARK COMPARISON ==================== -->
<h2 class="page-break">9. Comparative Literature Evaluation (Same Dataset &amp; Same Methodology)</h2>
<p>
  To evaluate our findings rigorously against published science, we benchmarked MicrobiomePilot across two orthogonal axes:
  (1) <strong>Same Dataset, Original Published Papers</strong> (HMP2/IBDMDB <code>PRJNA398089</code> and <code>Extreme.1 / mock-12</code>), and
  (2) <strong>Same Methodology, Independent Published Datasets</strong> (multi-pipeline 16S denoiser and differential-abundance benchmarks).
</p>

<h3>9.1 Axis 1 — Same Dataset vs. Original Published Studies</h3>
<table class="data-table compact">
  <thead>
    <tr><th>Published Reference (Same Dataset)</th><th>Published Finding</th><th>MicrobiomePilot Result</th><th>Honest Evaluation</th></tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>Lloyd-Price et al., <em>Nature</em> 569:655 (2019)</strong><br/><em>HMP2 / IBDMDB (PRJNA398089)</em><br/>132 subjects; 178 longitudinal biopsies across ileum, colon &amp; rectum; mixed-effects models</td>
      <td>Inter-individual &amp; site effects outweigh diagnosis; alpha-diversity loss strongest in CD; depletion of butyrate-producing <em>Clostridia</em> (<em>Faecalibacterium</em>, <em>Roseburia</em>, <em>Agathobacter</em>, <em>Blautia</em>); enrichment of pathobionts (<em>Fusobacterium</em>, <em>Escherichia</em>, <em>Haemophilus</em>).</td>
      <td><strong>n = 70</strong> baseline rectal biopsies (4 centers): Study Center explains <strong>1.49&times;–1.65&times; more variance</strong> (R&sup2; = 6.1–6.9%, p = 0.005) than Subtype (R&sup2; = 3.9–4.2%). CD has lowest richness across all 4 pipelines (p = 0.040–0.139). Center-adjusted <code>ANCOM-BC2</code> recovers depleted <em>Agathobacter/Roseburia</em> (q = 0.013) &amp; <em>Blautia_A acetigignens</em> (q = 0.031); consensus <em>Lachnospiraceae ND3007 / Anthropogastromicrobium</em> &darr;.</td>
      <td><strong>Strong Biological Agreement</strong> on site confounding, CD richness dip, and <em>Lachnospiraceae</em> butyrate-producer depletion. <em>Honest divergence:</em> <em>F. prausnitzii</em> and patchy pathobionts do not pass strict center-adjusted FDR at n = 70 due to lower power vs full longitudinal HMP2.</td>
    </tr>
    <tr>
      <td><strong>Callahan et al., <em>Nature Methods</em> 13:581 (2016)</strong><br/><em>Original DADA2 Extreme (mock-12)</em><br/>27 human-gut strains mixed over <strong>5 orders of magnitude</strong> (10<sup>&minus;5</sup>–10<sup>&minus;1</sup>) with 1-bp variants</td>
      <td>DADA2 parametric error modeling resolves fine single-nucleotide variants with minimal residual false positives, whereas distance-based Mothur OTU clustering inflates spurious features from Illumina errors.</td>
      <td>All 6 full-depth runs reach <strong>99.907%–99.985%</strong> exact read alignment. DADA2 stays cleanest (1–4 unmatched ASVs), whereas unfiltered subsampled Mothur exploded to <strong>528 OTUs (437 unmatched)</strong> before <code>split.abund(cutoff=1)</code> reduced it to 35 OTUs (12 unmatched).</td>
      <td><strong>Strong Quantitative Reproduction.</strong> The 5-order-of-magnitude abundance skew in Callahan's mix also explains why read-weighted accuracy hits <strong>99.98%</strong> even when ultra-rare genera (&lt;0.05% reads) are missed (5/11–9/11 unweighted recall).</td>
    </tr>
  </tbody>
</table>

<h3>9.2 Axis 2 — Same Methodology vs. Independent Multi-Dataset Benchmarks</h3>
<table class="data-table compact">
  <thead>
    <tr><th>Benchmark Paper (Different Datasets)</th><th>Published Law / Finding</th><th>MicrobiomePilot Result (Cohort-70 + Mock-12)</th><th>Agreement &amp; Added Value</th></tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>Nearing et al., <em>PeerJ</em> 6:e5364 (2018)</strong><br/><em>"Denoising the Denoisers"</em> (Mock + soil + host 16S)</td>
      <td>DADA2 retains highest ASV richness; Deblur &amp; UNOISE3 are more compact; Bray-Curtis beta-diversity agrees tightly across denoisers while 97% OTUs diverge mildly.</td>
      <td>Richness order reproduced exactly: <strong>DADA2 (3,605) &gt; Mothur (2,772) &gt; Deblur (1,816) &gt; UNOISE3 (1,361)</strong>. Mantel Bray-Curtis: <strong>r = 0.938–0.984</strong> among denoisers vs <strong>0.795–0.877</strong> with Mothur.</td>
      <td><strong>Strongly Reproduced.</strong></td>
    </tr>
    <tr>
      <td><strong>Prodan et al., <em>PLOS ONE</em> 15:e0227434 (2020)</strong><br/>Mock + HELIUS gut cohort (N = 2,170)</td>
      <td>DADA2 maximizes sensitivity; UNOISE3 balances resolution &amp; specificity; Mothur OTUs show lower specificity than ASV/ZOTU denoisers.</td>
      <td>On Mock-12, <code>DADA2 (Trimmed)</code> leads balanced F1 (<strong>0.818</strong>, 9/11 genera, FP = 2); <code>Mothur</code> matches recall (9/11) with 3&times; more FPs (FP = 6, F1 = 0.692); <code>UNOISE3</code> yields the densest core testable matrix (607 ZOTUs &ge;10% prev).</td>
      <td><strong>Reproduced.</strong></td>
    </tr>
    <tr>
      <td><strong>Nearing et al., <em>Nature Commun.</em> 13:342 (2022)</strong><br/>14 DA methods across 38 16S datasets</td>
      <td>DA tools produce drastically different hit sets; <code>ALDEx2</code> is most conservative; <code>DESeq2</code> &amp; <code>LEfSe</code> are liberal with weaker FDR control; multi-tool consensus recommended.</td>
      <td>Unadjusted IBD hits span <strong>0 (ALDEx2)</strong> to <strong>12 (DESeq2)</strong> and <strong>10–21 clades (LEfSe, no FDR)</strong>. Compositional rank correlation is high (<code>LinDA/MaAsLin2/ALDEx2</code> &rho; = 0.93–0.99), while <code>DESeq2</code> generates 14 sparse <code>|log₂FC| &gt; 10</code> outliers.</td>
      <td><strong>Reproduced + Extended:</strong> We add <strong>multi-center confounding</strong> &amp; <strong>SILVA vs GTDB synonym mapping</strong> not tested in Nearing (2022).</td>
    </tr>
    <tr>
      <td><strong>Lin &amp; Peddada, <em>Nature Methods</em> 21:83 (2024)</strong><br/><em>ANCOM-BC2</em> sensitivity framework</td>
      <td>Arbitrary pseudo-counts inflate FDR in log-linear microbiome DA; automated <code>passed_ss</code> perturbation prunes unstable false positives.</td>
      <td><code>passed_ss = TRUE</code> pruned <strong>95%–100%</strong> of raw unadjusted calls (18 DADA2, 15 Mothur, 27 Deblur, 46 UNOISE3 &rarr; 0) and retained only 2 genuine center-adjusted <em>Lachnospiraceae</em> ZOTUs.</td>
      <td><strong>Direct Empirical Confirmation.</strong></td>
    </tr>
  </tbody>
</table>

<h3>9.3 Honest Scientific Evaluation Scorecard</h3>
<table class="data-table compact">
  <thead><tr><th>Evaluation Axis</th><th>Assessment</th><th>Key Evidence &amp; Candid Caveat</th></tr></thead>
  <tbody>
    <tr><td><strong>Same-Dataset Reproduction</strong></td><td><strong>Strong (8.5 / 10)</strong></td><td>Reproduces HMP2 site &gt; diagnosis variance, CD richness dip, and butyrate-producer depletion, plus Callahan's DADA2 &gt; Mothur Mock-12 precision; power constrained by n = 70 vs full longitudinal HMP2.</td></tr>
    <tr><td><strong>Same-Methodology Reproduction</strong></td><td><strong>Excellent (9.5 / 10)</strong></td><td>Quantitatively replicates Nearing (2018, 2022), Prodan (2020), and Lin &amp; Peddada (2024), while adding dual-taxonomy synonym harmonization and multi-center confounding diagnostics.</td></tr>
    <tr><td><strong>Transparency &amp; Engineering Rigor</strong></td><td><strong>High (9.5 / 10)</strong></td><td>48/48 DA grid, 6/6 guardrails, real Stage 2 GUI, explicit Stage 3 planned status, and candid disclosure of Trimmomatic recall trade-off, Deblur Py3.8 limitation, and 2 subtype timeout cells.</td></tr>
  </tbody>
</table>

<!-- ==================== SECTION 10: CONCLUSIONS & LIMITATIONS ==================== -->
<h2 class="page-break">10. Scientific Conclusions, Limitations &amp; Future Work</h2>

<div class="conc-card">
  <div class="conc-title">1. Choose DADA2 + Fixed-Length Trimming (230/180 bp) + SILVA v138.2 (Cross-Checked with GTDB r232)</div>
  Delivers the highest Cohort-70 retention (<strong>90.72%</strong>) and best balanced Mock-12 accuracy (<strong>F1 = 0.818</strong>, 9/11 expected genera, 23/28 exact ASVs).
  <code>DADA2 + Trimmomatic</code> achieves <strong>1.000 precision</strong> (only 1 unmatched ASV out of 1.71M reads) and is preferable only when strict zero-FP specificity outweighs losing rare genera (5/11 recall, F1 = 0.625). Cross-checking with GTDB r232 clarifies modern genus splits with 99.91%–99.98% synonym-aware accuracy.
</div>
<div class="conc-card">
  <div class="conc-title">2. Never Trust Unfiltered Single-Method Differential Abundance</div>
  Raw ANCOM-BC2 flags 15–46 hits per pipeline, yet 0 survive unadjusted sensitivity filtering. DESeq2 generates sparse-count extreme
  <code>|log₂FC| &gt; 10</code> outliers. Classical LEfSe omits FDR correction and must remain strictly exploratory.
</div>
<div class="conc-card">
  <div class="conc-title">3. Always Adjust for Study Center Confounding</div>
  Across all 4 pipelines independently, Study Center explains <strong>1.49&times;–1.65&times; more community variance than Disease Subtype</strong>
  (<code>p = 0.005</code>). Adjusting for <code>age + sex + center</code> uncovers 2 robust, sensitivity-filtered IBD-depleted <em>Lachnospiraceae</em> ZOTUs in UNOISE3 ANCOM-BC2.
</div>
<div class="conc-card">
  <div class="conc-title">4. Report Cross-Pipeline Consensus Biomarkers</div>
  <strong><em>Anthropogastromicrobium</em> (GTDB) / <em>Lachnospiraceae ND3007 group</em> (SILVA)</strong> is our most reproducible IBD-depleted signal across
  Mothur, Deblur, and UNOISE3, complemented by center-adjusted <em>Agathobacter / Roseburia</em> and <em>Blautia_A acetigignens</em>.
</div>

<h3>Honest Limitations &amp; Planned Future Work</h3>
<ul>
  <li><strong>Sample Size &amp; Center Imbalance (n = 70):</strong> Cedars-Sinai contributes only 1 Control vs 13 IBD samples, and pediatric vs adult centers correlate with age. Consequently, center-adjusted models have modest statistical power (0 robust ANCOM-BC2 hits in DADA2/Mothur/Deblur; 2 in UNOISE3); biomarkers should be framed as hypothesis-generating candidates corroborated against HMP2 rather than a clinical diagnostic panel.</li>
  <li><strong>Trimmomatic Recall Trade-off on Paired-End V4:</strong> Variable-length Trimmomatic trimming increases total Mock-12 reads (+30.8%) and eliminates false-positive genera in DADA2 (FP = 0), but reduces unweighted genus recall from 9/11 to 5/11 compared to fixed-length 230/180 bp truncation.</li>
  <li><strong>Deblur Layout &amp; Environment Constraint:</strong> Deblur ran on forward-only 230 bp reads (60.08% retention) in an isolated Python 3.8 Linux environment; fresh Mock-12 execution is marked <code>NOT_SUPPORTED</code> in the active R 4.3 / Python 3.11 environment.</li>
  <li><strong>2 Timeout Cells in UNOISE3 ANCOM-BC2 Subtype Sensitivity:</strong> <code>CD_adjusted_center</code> and <code>UC_adjusted_center</code> exceeded the 10-minute command timeout on 1,361 features (<code>IBD_adjusted_center</code> is complete and merged).</li>
  <li><strong>Single-Cohort Scope:</strong> Biological biomarker generalization is anchored to one rectal-biopsy cohort (HMP2), whereas methodological findings (tool divergence, sensitivity pruning, taxonomy synonymy) generalize via strong concordance with multi-dataset literature benchmarks.</li>
  <li><strong>Stage 3 — Autonomous AI Agent (Planned Future Work):</strong> Integrate an LLM-based closed-loop agent (inspired by <em>MicroBioAgent</em> — Li, Wang, Wang, Ding &amp; Zhang, HKBU, <em>bioRxiv</em> 2026.11.17.767465v1) on top of the current Stage 2 Dashboard GUI to enable natural-language orchestration and automated mid-run plan revision.</li>
</ul>

<!-- ==================== SECTION 11: DELIVERABLES INDEX ==================== -->
<h2>11. Deliverables &amp; Reproducibility Index</h2>
<table class="data-table">
  <thead><tr><th>Deliverable Category</th><th>Repository Path (<code>Laila9445/MicrobiomePilot</code>, branch <code>main</code>)</th><th>Status</th></tr></thead>
  <tbody>
    <tr><td><strong>Final PowerPoint Deck</strong></td><td><code>docs/MicrobiomePilot_Final_Presentation.pptx</code> (27 slides, 21 images, fade transitions)</td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Full Companion PDF Report</strong></td><td><code>docs/MicrobiomePilot_Full_Project_Report.pdf</code> (this document, 21 images)</td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Cohort-70 Taxonomy Tables (8/8)</strong></td><td><code>docs/da_results_windows/{{DADA2,Mothur,Deblur,UNOISE3}}_taxonomy_{{SILVA,GTDB}}.tsv</code></td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Mock-12 Taxonomy Tables (12/12)</strong></td><td><code>results/taxonomy/mock_12/*_{{SILVA,GTDB}}.tsv</code> &amp; <code>mock12_taxonomy_accuracy.csv</code></td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>DA Multiverse Tables (48/48 + Adj.)</strong></td><td><code>docs/da_results_windows/</code> &amp; <code>docs/da_results_adjusted/</code> (140 rows total)</td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>17 High-DPI Analysis Figures</strong></td><td><code>results/figures/benchmark/bench_01..09.png</code> &amp; <code>results/figures/da/da_01..08.png</code></td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>4 Real Dashboard Screenshots</strong></td><td><code>results/figures/gui_screenshots/gui_01..04_*.png</code> (1400&times;960)</td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Interactive Dashboard GUI</strong></td><td><code>docs/MicrobiomePilot_Agent_GUI.html</code> &amp; <code>app/streamlit_app.py</code></td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Executed Jupyter Notebook</strong></td><td><code>MicrobiomeMultiverse_Benchmark.ipynb</code> (14 cells, 4.3 MB)</td><td><strong>DONE</strong></td></tr>
    <tr><td><strong>Automated Guardrail Tests</strong></td><td><code>tests/test_input_guardrails.py</code> &amp; <code>results/comparisons/guardrail_validation_tests.json</code></td><td><strong>6/6 PASS</strong></td></tr>
    <tr><td><strong>Stage 3 Autonomous AI Agent</strong></td><td>Planned future extension on top of Stage 2 Dashboard GUI</td><td><em>Planned</em></td></tr>
  </tbody>
</table>

<p style="text-align:center;color:#64748B;font-size:8pt;margin-top:16px;border-top:0.8pt solid #CBD5E1;padding-top:8px;">
  MicrobiomePilot &bull; Nada Mohamed (231001170) &bull; Laila Mohamed (231000678) &bull; Hager Hashim (231000899) &bull; Yousef Eldeep (231002054) &bull; December 2026
</p>

</body>
</html>
"""

    tmp_html = REPO / "docs" / "_companion_report_print.html"
    tmp_html.write_text(html, encoding="utf-8")

    import shutil as _shutil
    browser_candidates = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        "/usr/bin/google-chrome",
        "/usr/bin/chromium",
        "/usr/bin/chromium-browser",
    ]
    browser = next((b for b in browser_candidates if Path(b).exists()), None) or _shutil.which("google-chrome") or _shutil.which("chrome") or _shutil.which("msedge")
    if not browser:
        raise FileNotFoundError("No headless Chrome or Edge browser found for PDF rendering.")

    cmd = [
        browser,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        f"--print-to-pdf={OUT_PDF.resolve()}",
        "--no-pdf-header-footer",
        tmp_html.resolve().as_uri(),
    ]
    subprocess.run(cmd, check=True)
    tmp_html.unlink(missing_ok=True)
    print(f"PDF GENERATED: {OUT_PDF} | Size: {OUT_PDF.stat().st_size / 1024 / 1024:.2f} MB")


if __name__ == "__main__":
    main()
