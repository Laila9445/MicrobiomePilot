#!/usr/bin/env python3
"""
Generate all publication-grade Differential Abundance (8 plots) and
Sequence-Processing / Mock-12 Benchmark (2 plots) figures directly from
the verified MicrobiomePilot outputs on disk.

Outputs:
  results/figures/da/da_01_48combo_heatmap.png
  results/figures/da/da_02_volcano_grid.png
  results/figures/da/da_03_lefse_lda_silva_gtdb.png
  results/figures/da/da_04_method_concordance_matrix.png
  results/figures/da/da_05_adjusted_subtype_sensitivity.png
  results/figures/da/da_06_genus_consensus_bubble.png
  results/figures/da/da_07_deseq2_fc_diagnostics.png
  results/figures/da/da_08_ancombc2_sensitivity_filter.png
  results/figures/benchmark/bench_01_seq_processing_overview.png
  results/figures/benchmark/bench_02_mock12_recovery.png
  results/comparisons/mock12_full_depth_recovery.csv
  results/comparisons/da_concordance_summary.csv
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
import seaborn as sns

REPO = Path(__file__).resolve().parents[1]
WIN_DIR = REPO / "docs" / "da_results_windows"
ADJ_DIR = REPO / "docs" / "da_results_adjusted"
MOCK_SUB = REPO / "docs" / "mock_subsample" / "recovery_summary.csv"
SEQ_SUM = REPO / "results" / "standardized_inputs" / "cohort_70_sequence_processing_summary.csv"
OUT_DA = REPO / "results" / "figures" / "da"
OUT_BENCH = REPO / "results" / "figures" / "benchmark"
OUT_COMP = REPO / "results" / "comparisons"

for d in (OUT_DA, OUT_BENCH, OUT_COMP):
    d.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid", context="notebook", font_scale=1.0)
plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
    "font.family": "DejaVu Sans",
})

SEQ_ORDER = ["DADA2", "Mothur", "Deblur", "UNOISE3"]
TAX_ORDER = ["SILVA", "GTDB"]
DA_ORDER = ["ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2", "LEfSe"]
DA_Q_METHODS = ["ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2"]
IBD_COLOR = "#C0392B"
CTRL_COLOR = "#2471A3"
NEUTRAL_COLOR = "#BDC3C7"


def short_label(name: str, max_len: int = 34) -> str:
    s = str(name)
    if "." in s:
        s = s.split(".")[-1]
    s = s.replace("__", " ").replace("_", " ").strip()
    return s if len(s) <= max_len else s[: max_len - 1] + "…"


# ---------------------------------------------------------------------------
# Plot 1: 48-Combination Significant Feature Heatmap
# ---------------------------------------------------------------------------
def plot_48_heatmap():
    df = pd.read_csv(WIN_DIR / "combinations_48_summary.csv")
    sum_df = pd.read_csv(WIN_DIR / "summary.csv")

    fig, axes = plt.subplots(1, 3, figsize=(18.0, 6.2), gridspec_kw={"width_ratios": [1.25, 1.35, 1.05], "wspace": 0.42})

    for ax, tax in zip(axes[:2], TAX_ORDER):
        sub = df[df["taxonomy"] == tax].copy()
        mat = sub.pivot(index="da_method", columns="sequence_method", values="significant").reindex(index=DA_ORDER, columns=SEQ_ORDER)
        tested = sub.pivot(index="da_method", columns="sequence_method", values="tested").reindex(index=DA_ORDER, columns=SEQ_ORDER)

        annot = np.empty(mat.shape, dtype=object)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat.iloc[i, j]
                t = tested.iloc[i, j]
                if pd.isna(v):
                    annot[i, j] = "—"
                elif pd.isna(t):
                    annot[i, j] = f"{int(v)}\n(clades)"
                else:
                    annot[i, j] = f"{int(v)} / {int(t)}"

        sns.heatmap(
            mat.astype(float),
            ax=ax,
            annot=annot,
            fmt="",
            cmap="YlOrRd",
            vmin=0,
            vmax=22,
            linewidths=0.8,
            linecolor="white",
            cbar=(tax == "GTDB"),
            cbar_kws={"label": "Sig. count", "pad": 0.03} if tax == "GTDB" else None,
            annot_kws={"size": 9.5, "weight": "bold"},
        )
        ax.set_title(f"{tax} Taxonomy (24 combinations)", fontsize=12, fontweight="bold", pad=10)
        ax.set_xlabel("Sequence Processor", fontweight="bold")
        ax.set_ylabel("DA Method" if tax == "SILVA" else "", fontweight="bold")
        ax.tick_params(axis="y", rotation=0)

    # Right panel: ANCOM-BC2 raw vs sensitivity-filtered
    ax = axes[2]
    anc_raw = sum_df[sum_df["method"] == "ANCOM-BC2 (no sensitivity filter)"].set_index("denoiser").reindex(SEQ_ORDER)
    anc_fil = sum_df[sum_df["method"] == "ANCOM-BC2"].set_index("denoiser").reindex(SEQ_ORDER)
    x = np.arange(len(SEQ_ORDER))
    w = 0.36
    b1 = ax.bar(x - w / 2, anc_raw["significant"], w, label="Raw (no ss filter)", color="#E67E22", edgecolor="white")
    b2 = ax.bar(x + w / 2, anc_fil["significant"], w, label="Robust (passed ss)", color="#2E86C1", edgecolor="white")
    for b in b1:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.8, f"{int(b.get_height())}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    for b in b2:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.8, f"{int(b.get_height())}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(SEQ_ORDER, fontweight="bold")
    ax.set_ylabel("Significant Features (q < 0.05)", fontweight="bold")
    ax.set_title("ANCOM-BC2 Sensitivity Filter", fontsize=12, fontweight="bold", pad=10)
    ax.set_ylim(0, max(anc_raw["significant"].max() * 1.18, 10))
    ax.legend(frameon=True, fontsize=8.5, loc="upper left")

    fig.suptitle("Microbiome Multiverse — All 48 DA Combinations (Pooled IBD 50 vs Control 20, Unadjusted, ≥10% Prevalence)", fontsize=13.5, fontweight="bold", y=1.03)
    fig.text(0.5, -0.04, "Note: LEfSe reports exploratory LDA clades without multiple-testing correction. q-value methods use FDR < 0.05.", ha="center", fontsize=9, color="#555")
    out = OUT_DA / "da_01_48combo_heatmap.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 2: Multi-panel Volcano Grid (4 seq × 5 q-value DA methods)
# ---------------------------------------------------------------------------
def plot_volcano_grid():
    fig, axes = plt.subplots(len(SEQ_ORDER), len(DA_Q_METHODS), figsize=(20, 14), sharex=False, sharey=False)

    for r, seq in enumerate(SEQ_ORDER):
        df = pd.read_csv(WIN_DIR / f"{seq}_DA_results.csv")
        for c, meth in enumerate(DA_Q_METHODS):
            ax = axes[r, c]
            sub = df[df["method"] == meth].copy()
            sub["effect"] = pd.to_numeric(sub["effect_positive_means_higher_in_IBD"], errors="coerce")
            sub["q"] = pd.to_numeric(sub["q"], errors="coerce")
            sub = sub.dropna(subset=["effect", "q"])
            sub["neglogq"] = -np.log10(np.clip(sub["q"], 1e-12, 1.0))

            # Clip extreme display log2FC > 12 for readable volcano (annotate count)
            n_extreme = int((sub["effect"].abs() > 12).sum())
            sub["eff_plot"] = sub["effect"].clip(-12, 12)

            sig = sub["significant"].astype(str).str.lower() == "true"
            up = sig & (sub["effect"] > 0)
            dn = sig & (sub["effect"] < 0)
            ns = ~sig

            ax.scatter(sub.loc[ns, "eff_plot"], sub.loc[ns, "neglogq"], c=NEUTRAL_COLOR, s=14, alpha=0.55, edgecolors="none", rasterized=True)
            ax.scatter(sub.loc[up, "eff_plot"], sub.loc[up, "neglogq"], c=IBD_COLOR, s=30, alpha=0.9, edgecolors="white", linewidths=0.4, label="Higher in IBD")
            ax.scatter(sub.loc[dn, "eff_plot"], sub.loc[dn, "neglogq"], c=CTRL_COLOR, s=30, alpha=0.9, edgecolors="white", linewidths=0.4, label="Higher in Control")

            ax.axhline(-np.log10(0.05), color="#555", linestyle="--", linewidth=0.9, alpha=0.8)
            ax.axvline(0, color="#888", linestyle=":", linewidth=0.8, alpha=0.7)

            # Annotate up to 3 top significant hits
            top_hits = sub[sig].sort_values("q").head(3)
            for _, row in top_hits.iterrows():
                lbl = row.get("Genus_gtdb")
                if pd.isna(lbl) or str(lbl).strip() == "":
                    lbl = row.get("Genus_silva")
                if pd.isna(lbl) or str(lbl).strip() == "":
                    lbl = str(row["feature_id"])[:12]
                ax.annotate(
                    str(lbl),
                    (row["eff_plot"], row["neglogq"]),
                    xytext=(4, 3),
                    textcoords="offset points",
                    fontsize=6.5,
                    fontweight="bold",
                    color="#222",
                )

            if r == 0:
                ax.set_title(meth, fontsize=11.5, fontweight="bold", pad=8)
            if c == 0:
                ax.set_ylabel(f"{seq}\n−log₁₀(q)", fontsize=10, fontweight="bold")
            if r == len(SEQ_ORDER) - 1:
                ax.set_xlabel("Effect (+ higher in IBD)", fontsize=8.5)

            info = f"sig={int(sig.sum())}/{len(sub)}"
            if n_extreme > 0:
                info += f"\n({n_extreme} |eff|>12 clipped)"
            ax.text(0.03, 0.96, info, transform=ax.transAxes, va="top", ha="left", fontsize=7.2,
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#ddd", alpha=0.85))
            ax.tick_params(labelsize=7.5)

    handles = [
        Patch(facecolor=IBD_COLOR, label="Significant: higher in IBD (q < 0.05)"),
        Patch(facecolor=CTRL_COLOR, label="Significant: higher in Control (q < 0.05)"),
        Patch(facecolor=NEUTRAL_COLOR, label="Not significant"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 1.005), fontsize=10)
    fig.suptitle("Volcano Plots Across Sequence Processors × DA Methods (Pooled IBD vs Control, Unadjusted)", fontsize=14, fontweight="bold", y=1.035)
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out = OUT_DA / "da_02_volcano_grid.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 3: LEfSe LDA Diverging Bar Plots (SILVA & GTDB × 4 seq methods)
# ---------------------------------------------------------------------------
def plot_lefse_grid():
    fig, axes = plt.subplots(4, 2, figsize=(16, 15), sharex=True)
    for r, seq in enumerate(SEQ_ORDER):
        for c, tax in enumerate(TAX_ORDER):
            ax = axes[r, c]
            p = WIN_DIR / f"{seq}_LEfSe_{tax}.csv"
            df = pd.read_csv(p)
            df["scores"] = pd.to_numeric(df["scores"], errors="coerce")
            df = df.dropna(subset=["scores"]).copy()
            # Keep top 12 by |LDA score|
            df["abs_s"] = df["scores"].abs()
            df = df.sort_values("abs_s", ascending=False).head(12).sort_values("scores")
            colors = [IBD_COLOR if v > 0 else CTRL_COLOR for v in df["scores"]]
            labels = [short_label(f, 36) for f in df["features"]]
            y = np.arange(len(df))
            ax.barh(y, df["scores"], color=colors, edgecolor="white", height=0.72)
            ax.set_yticks(y)
            ax.set_yticklabels(labels, fontsize=7.8)
            ax.axvline(0, color="#333", linewidth=0.9)
            ax.axvline(2, color="#bbb", linestyle="--", linewidth=0.7)
            ax.axvline(-2, color="#bbb", linestyle="--", linewidth=0.7)
            if r == 0:
                ax.set_title(f"LEfSe — {tax}", fontsize=12, fontweight="bold", pad=8)
            if c == 0:
                ax.set_ylabel(seq, fontsize=11, fontweight="bold")
            if r == 3:
                ax.set_xlabel("LDA Score (+ IBD enriched, − Control enriched)", fontsize=9.5, fontweight="bold")
            ax.tick_params(axis="x", labelsize=8.5)

    handles = [
        Patch(facecolor=IBD_COLOR, label="Enriched in IBD (LDA > 0)"),
        Patch(facecolor=CTRL_COLOR, label="Enriched in Control (LDA < 0)"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=True, bbox_to_anchor=(0.5, 1.005), fontsize=10)
    fig.suptitle("LEfSe Exploratory Biomarkers (Top 12 Clades per Pipeline × Taxonomy, Unadjusted)", fontsize=14, fontweight="bold", y=1.03)
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out = OUT_DA / "da_03_lefse_lda_silva_gtdb.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 4: Effect-Size Concordance Matrix (Spearman ρ across DA methods within each pipeline)
# ---------------------------------------------------------------------------
def plot_concordance():
    fig, axes = plt.subplots(2, 2, figsize=(13, 10.5))
    records = []

    for ax, seq in zip(axes.flat, SEQ_ORDER):
        df = pd.read_csv(WIN_DIR / f"{seq}_DA_results.csv")
        piv = df[df["method"].isin(DA_Q_METHODS)].pivot_table(
            index="feature_id",
            columns="method",
            values="effect_positive_means_higher_in_IBD",
            aggfunc="first",
        ).reindex(columns=DA_Q_METHODS)
        corr = piv.corr(method="spearman")
        for m1 in DA_Q_METHODS:
            for m2 in DA_Q_METHODS:
                if m1 < m2:
                    records.append({
                        "sequence_method": seq,
                        "method_1": m1,
                        "method_2": m2,
                        "spearman_rho": round(float(corr.loc[m1, m2]), 4) if pd.notna(corr.loc[m1, m2]) else np.nan,
                        "n_shared": int(piv[[m1, m2]].dropna().shape[0]),
                    })

        mask = np.triu(np.ones_like(corr, dtype=bool), k=1)
        sns.heatmap(
            corr,
            mask=mask,
            ax=ax,
            annot=True,
            fmt=".2f",
            cmap="RdBu_r",
            vmin=-1,
            vmax=1,
            center=0,
            square=True,
            linewidths=0.8,
            cbar_kws={"shrink": 0.8, "label": "Spearman ρ"} if seq in ("Mothur", "UNOISE3") else None,
            cbar=(seq in ("Mothur", "UNOISE3")),
            annot_kws={"size": 9, "weight": "bold"},
        )
        ax.set_title(f"{seq} (n={len(piv)} features)", fontsize=12, fontweight="bold", pad=8)
        ax.set_xlabel("")
        ax.set_ylabel("")

    pd.DataFrame(records).to_csv(OUT_COMP / "da_concordance_summary.csv", index=False)
    fig.suptitle("Within-Pipeline Effect-Size Concordance Across DA Methods (Spearman ρ, IBD vs Control)", fontsize=13.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = OUT_DA / "da_04_method_concordance_matrix.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 5: Covariate Adjustment & Subtype Sensitivity
# ---------------------------------------------------------------------------
def plot_adjusted_sensitivity():
    adj = pd.read_csv(ADJ_DIR / "summary.csv")
    unadj = pd.read_csv(WIN_DIR / "summary.csv").copy()
    unadj["run"] = "IBD_unadjusted"
    unadj = unadj[["run", "denoiser", "method", "tested", "significant"]]
    all_df = pd.concat([unadj, adj], ignore_index=True)

    run_order = [
        "IBD_unadjusted", "IBD_adjusted", "IBD_adjusted_center",
        "CD_unadjusted", "CD_adjusted_center",
        "UC_unadjusted", "UC_adjusted_center",
    ]
    run_labels = [
        "IBD\nUnadj", "IBD\nAge+Sex", "IBD\nAge+Sex+Ctr",
        "CD\nUnadj", "CD\nAge+Sex+Ctr",
        "UC\nUnadj", "UC\nAge+Sex+Ctr",
    ]
    methods = ["ALDEx2", "ANCOM-BC2", "ANCOM-BC2 (no sensitivity filter)", "DESeq2", "LinDA", "MaAsLin2"]

    fig, axes = plt.subplots(2, 2, figsize=(16, 10.5), sharex=True, sharey=False)
    for ax, seq in zip(axes.flat, SEQ_ORDER):
        sub = all_df[all_df["denoiser"] == seq]
        mat = sub.pivot_table(index="method", columns="run", values="significant", aggfunc="first").reindex(index=methods, columns=run_order)
        sns.heatmap(
            mat,
            ax=ax,
            annot=True,
            fmt=".0f",
            cmap="magma_r",
            vmin=0,
            linewidths=0.7,
            linecolor="white",
            cbar_kws={"label": "Sig. features"},
            annot_kws={"size": 8.5, "weight": "bold"},
        )
        ax.set_title(f"{seq}", fontsize=12.5, fontweight="bold", pad=8)
        ax.set_xticklabels(run_labels, rotation=25, ha="right", fontsize=8.5)
        ax.set_yticklabels(["ALDEx2", "ANCOM-BC2\n(robust)", "ANCOM-BC2\n(no ss filter)", "DESeq2", "LinDA", "MaAsLin2"], fontsize=8.5)
        ax.set_xlabel("")
        ax.set_ylabel("")

    fig.suptitle("Covariate Adjustment & Subtype Sensitivity — Significant Features (q < 0.05) Across Models", fontsize=14, fontweight="bold", y=1.01)
    fig.text(0.5, -0.02, "Blank cells indicate runs where a model did not converge / was skipped. Adding Center dramatically shifts raw ANCOM-BC2, DESeq2, and MaAsLin2 calls.", ha="center", fontsize=9, color="#555")
    plt.tight_layout()
    out = OUT_DA / "da_05_adjusted_subtype_sensitivity.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 6: Genus-Level Cross-Pipeline Consensus Bubble Plot
# ---------------------------------------------------------------------------
def plot_genus_consensus():
    gc = pd.read_csv(ADJ_DIR / "genus_comparison.csv")
    # Focus on GTDB genera seen in >=2 sequence processors OR top recurrent genera across runs
    sub = gc[(gc["database"] == "GTDB") & (gc["n_seq"] >= 2)].copy()
    if sub.empty:
        sub = gc[gc["database"] == "GTDB"].copy()

    # Keep top 22 genera by total pipeline appearances
    top_genera = sub.groupby("genus")["n_seq"].sum().sort_values(ascending=False).head(22).index.tolist()
    sub = sub[sub["genus"].isin(top_genera)].copy()
    run_order = [r for r in ["IBD_unadjusted", "IBD_adjusted", "IBD_adjusted_center", "CD_unadjusted", "CD_adjusted_center", "UC_unadjusted", "UC_adjusted_center"] if r in sub["run"].unique()]
    run_map = {r: i for i, r in enumerate(run_order)}
    gen_order = sorted(top_genera, key=lambda g: sub[sub["genus"] == g]["n_seq"].sum())
    gen_map = {g: i for i, g in enumerate(gen_order)}

    fig, ax = plt.subplots(figsize=(12.5, 9.0))
    for _, row in sub.iterrows():
        x = run_map[row["run"]]
        y = gen_map[row["genus"]]
        n = int(row["n_seq"])
        col = IBD_COLOR if str(row["direction"]).lower().startswith("high") else CTRL_COLOR
        ax.scatter(x, y, s=n * 170, c=col, alpha=0.85, edgecolors="white", linewidths=1.2)
        ax.text(x, y, str(n), ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")

    ax.set_xticks(range(len(run_order)))
    ax.set_xticklabels([r.replace("_", "\n") for r in run_order], fontsize=9, fontweight="bold")
    ax.set_yticks(range(len(gen_order)))
    ax.set_yticklabels(gen_order, fontsize=9.5, style="italic")
    ax.set_xlim(-0.6, len(run_order) - 0.4)
    ax.set_ylim(-0.7, len(gen_order) - 0.3)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.set_title("Cross-Pipeline Genus Consensus (GTDB r232) — Genera Flagged by ≥2 Sequence Processors", fontsize=13, fontweight="bold", pad=12)

    handles = [
        Patch(facecolor=IBD_COLOR, label="Higher in IBD / CD / UC"),
        Patch(facecolor=CTRL_COLOR, label="Lower in IBD / CD / UC (higher in Control)"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, fontsize=9.5, title="Bubble size & label = # seq pipelines (max 4)")
    plt.tight_layout()
    out = OUT_DA / "da_06_genus_consensus_bubble.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 7: DESeq2 Sparse-Count & Extreme log2FC Diagnostic
# ---------------------------------------------------------------------------
def plot_deseq2_diagnostics():
    df = pd.read_csv(ADJ_DIR / "deseq2_prevalence_check.csv")
    df["log2FC"] = pd.to_numeric(df["log2FC"], errors="coerce")
    df["padj"] = pd.to_numeric(df["padj"], errors="coerce")
    df["case_pct"] = 100.0 * df["case_present"] / df["case_n"]
    df["ctrl_pct"] = 100.0 * df["control_present"] / df["control_n"]
    df["is_large"] = df["large_fc"].astype(str).str.lower() == "true"
    df["is_rare"] = df["rare_in_both"].astype(str).str.lower() == "true"

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.8))

    # Left: abs(log2FC) vs min(case_pct, ctrl_pct)
    ax = axes[0]
    for is_l, lbl, col in [(False, "Standard |log₂FC| ≤ 10", "#2E86C1"), (True, "Extreme |log₂FC| > 10 (sparse artefact risk)", "#C0392B")]:
        s = df[df["is_large"] == is_l]
        ax.scatter(s["case_pct"], s["log2FC"].abs(), c=col, s=55, alpha=0.8, edgecolors="white", linewidths=0.5, label=f"{lbl} (n={len(s)})")
    ax.axhline(10, color="#C0392B", linestyle="--", linewidth=1.0, alpha=0.7)
    ax.set_xlabel("Case Prevalence (%)", fontweight="bold")
    ax.set_ylabel("|log₂ Fold Change|", fontweight="bold")
    ax.set_title("DESeq2 Significant Hits: Fold-Change vs Prevalence", fontsize=11.5, fontweight="bold")
    ax.legend(frameon=True, fontsize=8.5)

    # Right: Case prevalence vs Control prevalence
    ax = axes[1]
    for denoiser, marker in zip(SEQ_ORDER, ["o", "s", "^", "D"]):
        s = df[df["denoiser"] == denoiser]
        if s.empty: continue
        ax.scatter(s["ctrl_pct"], s["case_pct"], c=np.where(s["is_large"], "#C0392B", "#2E86C1"), marker=marker, s=60, alpha=0.8, edgecolors="white", linewidths=0.5, label=f"{denoiser} (n={len(s)})")
    ax.plot([0, 100], [0, 100], "--", color="#888", linewidth=0.9)
    ax.set_xlabel("Control Prevalence (%)", fontweight="bold")
    ax.set_ylabel("Case Prevalence (%)", fontweight="bold")
    ax.set_title("Case vs Control Presence of DESeq2 Hits", fontsize=11.5, fontweight="bold")
    ax.legend(frameon=True, fontsize=8.5, title="Pipeline (red = extreme FC)")

    fig.suptitle("DESeq2 Sparse-Count & Extreme Fold-Change Diagnostics (All Contrasts)", fontsize=13.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    out = OUT_DA / "da_07_deseq2_fc_diagnostics.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 8: ANCOM-BC2 Sensitivity Filter Across All Runs
# ---------------------------------------------------------------------------
def plot_ancombc2_filter():
    adj = pd.read_csv(ADJ_DIR / "summary.csv")
    unadj = pd.read_csv(WIN_DIR / "summary.csv").copy()
    unadj["run"] = "IBD_unadjusted"
    all_df = pd.concat([unadj[["run", "denoiser", "method", "tested", "significant"]], adj], ignore_index=True)
    anc = all_df[all_df["method"].isin(["ANCOM-BC2", "ANCOM-BC2 (no sensitivity filter)"])].copy()

    runs = ["IBD_unadjusted", "IBD_adjusted", "IBD_adjusted_center", "CD_unadjusted", "CD_adjusted_center", "UC_unadjusted", "UC_adjusted_center"]
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.8), sharey=True)
    for ax, seq in zip(axes, SEQ_ORDER):
        s = anc[anc["denoiser"] == seq]
        raw = [float(s[(s["run"] == r) & (s["method"] == "ANCOM-BC2 (no sensitivity filter)")]["significant"].sum()) for r in runs]
        fil = [float(s[(s["run"] == r) & (s["method"] == "ANCOM-BC2")]["significant"].sum()) for r in runs]
        x = np.arange(len(runs))
        w = 0.38
        ax.bar(x - w / 2, raw, w, label="Raw (no ss filter)", color="#E67E22")
        ax.bar(x + w / 2, fil, w, label="Robust (passed ss)", color="#2E86C1")
        ax.set_xticks(x)
        ax.set_xticklabels(["IBD\nU", "IBD\nA", "IBD\nA+C", "CD\nU", "CD\nA+C", "UC\nU", "UC\nA+C"], fontsize=8)
        ax.set_title(seq, fontsize=12, fontweight="bold")
        if seq == "DADA2":
            ax.set_ylabel("Significant Features (q < 0.05)", fontweight="bold")
        if seq == "UNOISE3":
            ax.legend(frameon=True, fontsize=8.5, loc="upper right")

    fig.suptitle("ANCOM-BC2 Sensitivity Filter Impact Across All Models & Subtypes (U=Unadjusted, A=Age+Sex, A+C=Age+Sex+Center)", fontsize=12.5, fontweight="bold", y=1.03)
    plt.tight_layout()
    out = OUT_DA / "da_08_ancombc2_sensitivity_filter.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 9: Area A — Cohort-70 Sequence Processing Overview
# ---------------------------------------------------------------------------
def plot_seq_overview():
    df = pd.read_csv(SEQ_SUM).copy()
    # Normalize method names
    m_map = {k.lower(): k for k in SEQ_ORDER}
    df["label"] = df["sequence_method"].str.lower().map(m_map).fillna(df["sequence_method"])
    df = df.set_index("label").reindex(SEQ_ORDER).reset_index()

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    pal = ["#1F618D", "#117A65", "#B9770E", "#7D3C98"]

    # Features
    b = axes[0].bar(df["label"], df["n_features"], color=pal, edgecolor="white")
    for bar in b:
        axes[0].text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 50, f"{int(bar.get_height()):,}", ha="center", va="bottom", fontweight="bold", fontsize=9.5)
    axes[0].set_title("Total Features (ASV / OTU / ZOTU)", fontweight="bold")
    axes[0].set_ylabel("Count")

    # Read retention %
    ret_col = "retention_from_trimmed_pct"
    b = axes[1].bar(df["label"], df[ret_col], color=pal, edgecolor="white")
    for bar in b:
        axes[1].text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.2, f"{bar.get_height():.1f}%", ha="center", va="bottom", fontweight="bold", fontsize=9.5)
    axes[1].set_title("Read Retention (from Trimmed Input %)", fontweight="bold")
    axes[1].set_ylim(0, 108)
    axes[1].set_ylabel("% of Trimmed Read Pairs")

    # >=10% prevalence features
    prev_col = "features_ge10pct_prevalence"
    b = axes[2].bar(df["label"], df[prev_col], color=pal, edgecolor="white")
    for bar in b:
        axes[2].text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 10, f"{int(bar.get_height()):,}", ha="center", va="bottom", fontweight="bold", fontsize=9.5)
    axes[2].set_title("Features Passing ≥10% Prevalence Filter", fontweight="bold")
    axes[2].set_ylabel("Tested DA Features")

    fig.suptitle("Area A — Cohort-70 Sequence Processing Comparison (n = 70 samples)", fontsize=13.5, fontweight="bold", y=1.03)
    plt.tight_layout()
    out = OUT_BENCH / "bench_01_seq_processing_overview.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 10: Area B — Mock-12 Benchmark (Full-Depth & Subsampled)
# ---------------------------------------------------------------------------
def compute_mock_full_depth() -> pd.DataFrame:
    exp_fa = REPO / "mock data" / "source" / "expected-sequences.fasta"
    rows = []
    runs = [
        ("DADA2 (Trimmed)", REPO / "results/mock_12/dada2/representative_sequences.fasta", REPO / "results/mock_12/dada2/dada2_mock12_counts.tsv"),
        ("DADA2 (Trimmomatic)", REPO / "results/mock_12/dada2_trimmomatic/representative_sequences.fasta", REPO / "results/mock_12/dada2_trimmomatic/dada2_trimmomatic_counts.tsv"),
        ("Mothur (Trimmed)", REPO / "results/mock_12/mothur/mothur_rep_clean.fasta", REPO / "results/mock_12/mothur/mothur_counts.tsv"),
        ("Mothur (Trimmomatic)", REPO / "results/mock_12/mothur_trimmomatic/mothur_trimmomatic_rep_clean.fasta", REPO / "results/mock_12/mothur_trimmomatic/mothur_trimmomatic_counts.tsv"),
        ("UNOISE3 (Trimmed)", REPO / "results/mock_12/unoise3/zotus_clean_headers.fasta", REPO / "results/mock_12/unoise3/unoise3_mock12_counts.tsv"),
        ("UNOISE3 (Trimmomatic)", REPO / "results/mock_12/unoise3_trimmomatic/zotus_clean_headers.fasta", REPO / "results/mock_12/unoise3_trimmomatic/unoise3_trimmomatic_counts.tsv"),
    ]
    tmp = Path("/tmp/mm_mock_b6.tsv")
    for label, fa, cnt_p in runs:
        if not fa.exists() or not cnt_p.exists():
            continue
        subprocess.run(
            ["vsearch", "--usearch_global", str(fa), "--db", str(exp_fa), "--id", "0.90", "--strand", "both", "--blast6out", str(tmp), "--quiet"],
            check=False,
        )
        cnt = pd.read_csv(cnt_p, sep="\t", index_col=0)
        tot = int(cnt.iloc[:, 0].sum())
        if tmp.exists() and tmp.stat().st_size > 0:
            m = pd.read_csv(tmp, sep="\t", header=None, names=["q", "s", "pid", "alen", "mm", "gap", "qs", "qe", "ss", "se", "e", "b"])
            m = m.sort_values("pid", ascending=False).drop_duplicates("q")
        else:
            m = pd.DataFrame(columns=["q", "s", "pid"])
        exact = m[m["pid"] >= 99.9]
        near = m[(m["pid"] >= 97.0) & (m["pid"] < 99.9)]
        def rsum(ids):
            keep = [i for i in ids if i in cnt.index]
            return int(cnt.loc[keep].iloc[:, 0].sum()) if keep else 0
        ex_r = rsum(exact["q"])
        ne_r = rsum(near["q"])
        un_r = tot - ex_r - ne_r
        rows.append({
            "run": label,
            "features": len(cnt),
            "exact": len(exact),
            "near_97": len(near),
            "unmatched": len(cnt) - len(exact) - len(near),
            "total_reads": tot,
            "pct_reads_exact": round(100.0 * ex_r / tot, 3),
            "pct_reads_near_97": round(100.0 * ne_r / tot, 3),
            "pct_reads_unmatched": round(100.0 * un_r / tot, 3),
        })
    tmp.unlink(missing_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_COMP / "mock12_full_depth_recovery.csv", index=False)
    return df


def plot_mock_recovery():
    full_df = compute_mock_full_depth()
    sub_df = pd.read_csv(MOCK_SUB)

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.4))

    # Panel 1: Full-depth stacked features
    ax = axes[0]
    x = np.arange(len(full_df))
    ax.bar(x, full_df["exact"], label="Exact (100% ID)", color="#27AE60")
    ax.bar(x, full_df["near_97"], bottom=full_df["exact"], label="Near (97–99.9%)", color="#F39C12")
    ax.bar(x, full_df["unmatched"], bottom=full_df["exact"] + full_df["near_97"], label="Unmatched (<97%)", color="#C0392B")
    use_log = full_df["features"].max() > 100
    if use_log:
        ax.set_yscale("log")
        ax.set_ylim(1, max(full_df["features"].max() * 3.0, 1500))
    else:
        ax.set_ylim(0, full_df["features"].max() * 1.28)
    for i, r in full_df.iterrows():
        y_pos = r["features"] * 1.18 if use_log else r["features"] + 0.8
        ax.text(i, y_pos, f"{int(r['features'])}\n({r['pct_reads_exact']:.2f}%)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(full_df["run"], rotation=16, ha="right", fontsize=8.8)
    ax.set_ylabel("Recovered Features" + (" (log scale)" if use_log else ""))
    ax.set_title("Full-Depth QC Mock-12 Features", fontweight="bold")
    ax.legend(fontsize=8, frameon=True, loc="upper left")

    # Panel 2: Subsampled mock-12 (log scale features)
    ax = axes[1]
    x2 = np.arange(len(sub_df))
    ax.bar(x2, sub_df["exact"], label="Exact (100% ID)", color="#27AE60")
    ax.bar(x2, sub_df["near_97"], bottom=sub_df["exact"], label="Near (97–99.9%)", color="#F39C12")
    ax.bar(x2, sub_df["unmatched"], bottom=sub_df["exact"] + sub_df["near_97"], label="Unmatched (<97%)", color="#C0392B")
    ax.set_yscale("log")
    for i, r in sub_df.iterrows():
        ax.text(i, r["features"] * 1.18, f"{int(r['features'])}\n({int(r['exact'])} exact)", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax.set_xticks(x2)
    ax.set_xticklabels(sub_df["method"], fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Recovered Features (log scale)")
    ax.set_title("Subsampled Mock-12", fontweight="bold")
    ax.set_ylim(1, 1500)

    # Panel 3: Exact read recovery (%)
    ax = axes[2]
    all_labels = list(full_df["run"]) + [f"{m} (sub)" for m in sub_df["method"]]
    all_pct = list(full_df["pct_reads_exact"]) + list(sub_df["pct_reads_exact"])
    pal = ["#1F618D", "#5499C7", "#117A65", "#48C9B0", "#7D3C98", "#A569BD", "#27AE60", "#58D68D", "#F39C12"]
    cols = pal[:len(all_labels)]
    b = ax.barh(all_labels[::-1], all_pct[::-1], color=cols[::-1], edgecolor="white")
    min_pct = min(all_pct) if all_pct else 98.0
    x_lo = max(0.0, min(98.0, np.floor(min_pct - 1.0)))
    ax.set_xlim(x_lo, 100.2)
    for bar in b:
        ax.text(bar.get_width() - (100.2 - x_lo) * 0.02, bar.get_y() + bar.get_height() / 2, f"{bar.get_width():.2f}%", ha="right", va="center", color="white", fontsize=8.2, fontweight="bold")
    ax.set_xlabel("Reads Matching Expected Mock-12 (100% ID, %)")
    ax.set_title("Exact Read Recovery (%)", fontweight="bold")

    fig.suptitle("Area B — Mock-12 (Extreme.1) Ground-Truth Recovery Benchmark", fontsize=13.5, fontweight="bold", y=1.03)
    plt.tight_layout()
    out = OUT_BENCH / "bench_02_mock12_recovery.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    plot_48_heatmap()
    plot_volcano_grid()
    plot_lefse_grid()
    plot_concordance()
    plot_adjusted_sensitivity()
    plot_genus_consensus()
    plot_deseq2_diagnostics()
    plot_ancombc2_filter()
    plot_seq_overview()
    plot_mock_recovery()
    print("ALL 10 PLOTS GENERATED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
