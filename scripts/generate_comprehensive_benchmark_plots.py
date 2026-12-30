#!/usr/bin/env python3
"""
Generate 6 comprehensive synthesis & benchmarking figures for MicrobiomePilot:
  1. bench_04_pca_cohort70_all_pipelines.png  — CLR-PCA across all 4 pipelines (Subtype vs Center + R² / p)
  2. bench_05_mock12_confusion_matrices.png   — Mock-12 genus TP/FP/FN confusion matrices + 11-genus detection matrix
  3. bench_06_top25_genera_heatmap.png        — Clustered Cohort-70 top 25 genera heatmap (Subtype & Center bars)
  4. bench_07_alpha_diversity.png             — Observed / Shannon / Simpson alpha diversity across all 4 pipelines
  5. bench_08_beta_diversity_concordance.png  — Bray-Curtis dissimilarity concordance (Mantel-style r) across 4 pipelines
  6. bench_09_master_benchmark_scorecard.png  — Master normalized benchmarking scorecard heatmap

All numbers are computed directly from verified files on disk.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.stats import kruskal, pearsonr, spearmanr
from scipy.cluster.hierarchy import linkage, leaves_list
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns

REPO = Path(__file__).resolve().parents[1]
STD = REPO / "results" / "standardized_inputs"
WIN = REPO / "docs" / "da_results_windows"
MOCK_TAX = REPO / "results" / "taxonomy" / "mock_12"
COMP = REPO / "results" / "comparisons"
OUT = REPO / "results" / "figures" / "benchmark"
OUT.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid", font_scale=0.95)
plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
    "font.family": "DejaVu Sans",
})

PIPELINES = [("DADA2", "dada2"), ("Mothur", "mothur"), ("Deblur", "deblur"), ("UNOISE3", "unoise3")]
SUBTYPE_COLORS = {"Control": "#2471A3", "Crohns": "#C0392B", "Ulcerative_colitis": "#E67E22"}
SUBTYPE_LABELS = {"Control": "Control (n=20)", "Crohns": "Crohn's (n=32)", "Ulcerative_colitis": "UC (n=18)"}
CENTER_COLORS = {
    "Cincinnati": "#1F618D",
    "MGH": "#117A65",
    "Cedars-Sinai": "#7D3C98",
    "MGH Pediatrics": "#D68910",
}

SYNONYMS = {
    "phocaeicola": "bacteroides",
    "agathobacter": "eubacterium",
    "mediterraneibacter": "ruminococcus",
    "segatella": "prevotella",
    "hoylesella": "prevotella",
    "thomasclavelia": "clostridium",
    "anaerocolumna": "clostridium",
    "allocoprococcus": "coprococcus",
    "specibacter": "paraprevotella",
    "erysipelatoclostridium": "clostridium",
    "coprobacillus": "clostridium",
    "lachnoclostridium": "clostridium",
    "lacrimispora": "clostridium",
    "herbinix": "clostridium",
    "ruminiclostridium": "clostridium",
    "acetivibrio": "clostridium",
    "hungatella": "clostridium",
    "blautia": "clostridium",
    "blautia_a": "clostridium",
    "dorea": "coprococcus",
    "faecalicatena": "clostridium",
    "bacteroides_b": "bacteroides",
    "bacteroides_a": "bacteroides",
    "bacteroides_h": "bacteroides",
    "prevotella_9": "prevotella",
    "prevotella_7": "prevotella",
}


def clr_transform(counts: pd.DataFrame, pseudocount: float = 0.5) -> np.ndarray:
    """Centered log-ratio transform on samples × features matrix."""
    x = counts.T.values.astype(float) + pseudocount
    logx = np.log(x)
    return logx - logx.mean(axis=1, keepdims=True)


def permanova_r2(dist_mat: np.ndarray, groups: np.ndarray, n_perm: int = 199, seed: int = 42) -> tuple[float, float]:
    """Quick exact-formula PERMANOVA R² and permutation p-value."""
    rng = np.random.default_rng(seed)
    n = len(groups)
    D2 = dist_mat ** 2
    sst = D2.sum() / (2.0 * n)

    def ss_within(g):
        s = 0.0
        for lbl in np.unique(g):
            idx = np.where(g == lbl)[0]
            if len(idx) > 1:
                s += D2[np.ix_(idx, idx)].sum() / (2.0 * len(idx))
        return s

    ssw = ss_within(groups)
    r2_obs = 1.0 - ssw / sst if sst > 0 else 0.0
    k = len(np.unique(groups))
    f_obs = ((sst - ssw) / (k - 1)) / (ssw / (n - k)) if ssw > 0 and k > 1 else 0.0
    ge = 0
    for _ in range(n_perm):
        gp = rng.permutation(groups)
        sswp = ss_within(gp)
        fp = ((sst - sswp) / (k - 1)) / (sswp / (n - k)) if sswp > 0 and k > 1 else 0.0
        if fp >= f_obs:
            ge += 1
    p_val = (ge + 1) / (n_perm + 1)
    return float(r2_obs), float(p_val)


def load_meta() -> pd.DataFrame:
    return pd.read_csv(STD / "cohort_70_unified_metadata.csv").set_index("sample_id")


def load_counts(key: str, meta: pd.DataFrame) -> pd.DataFrame:
    df = pd.read_csv(STD / f"{key}_counts.tsv", sep="\t", index_col=0)
    return df[meta.index.tolist()]


# ---------------------------------------------------------------------------
# Plot 1: CLR-PCA across all 4 pipelines (Subtype vs Center + PERMANOVA R²)
# ---------------------------------------------------------------------------
def plot_pca_grid(meta: pd.DataFrame):
    fig, axes = plt.subplots(4, 2, figsize=(13.5, 17.5))
    subtypes = meta["subtype"].values
    centers = meta["center"].values
    stats_rows = []

    for r, (label, key) in enumerate(PIPELINES):
        cnt = load_counts(key, meta)
        # Keep >=10% prevalence features for stable CLR PCA
        prev = (cnt > 0).mean(axis=1)
        cnt_f = cnt.loc[prev >= 0.10]
        X = clr_transform(cnt_f)
        Xc = X - X.mean(axis=0, keepdims=True)
        U, S, _ = np.linalg.svd(Xc, full_matrices=False)
        var = (S ** 2) / np.sum(S ** 2) * 100.0
        pc1, pc2 = U[:, 0] * S[0], U[:, 1] * S[1]

        # Aitchison distance (= Euclidean on CLR) for PERMANOVA
        dist = squareform(pdist(X, metric="euclidean"))
        r2_sub, p_sub = permanova_r2(dist, subtypes)
        r2_ctr, p_ctr = permanova_r2(dist, centers)
        stats_rows.append({
            "pipeline": label,
            "features_ge10pct": len(cnt_f),
            "pc1_var_pct": round(var[0], 1),
            "pc2_var_pct": round(var[1], 1),
            "permanova_r2_subtype": round(r2_sub, 3),
            "permanova_p_subtype": round(p_sub, 4),
            "permanova_r2_center": round(r2_ctr, 3),
            "permanova_p_center": round(p_ctr, 4),
            "center_to_subtype_ratio": round(r2_ctr / max(r2_sub, 1e-6), 2),
        })

        # Left: Subtype
        ax = axes[r, 0]
        for st, col in SUBTYPE_COLORS.items():
            m = subtypes == st
            ax.scatter(pc1[m], pc2[m], c=col, s=55, alpha=0.88, edgecolors="white", linewidths=0.6, label=SUBTYPE_LABELS[st])
        ax.set_ylabel(f"{label}\nPC2 ({var[1]:.1f}%)", fontweight="bold", fontsize=10)
        ax.set_xlabel(f"PC1 ({var[0]:.1f}%)" if r == 3 else "")
        ax.text(0.03, 0.96, f"PERMANOVA Subtype\nR² = {r2_sub:.3f}, p = {p_sub:.3f}", transform=ax.transAxes,
                va="top", ha="left", fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#ccc", alpha=0.9))
        if r == 0:
            ax.set_title("Colored by Disease Subtype (CD / UC / Control)", fontweight="bold", fontsize=11.5, pad=8)
            ax.legend(fontsize=7.8, loc="lower right", frameon=True)

        # Right: Center
        ax = axes[r, 1]
        for ct, col in CENTER_COLORS.items():
            m = centers == ct
            ax.scatter(pc1[m], pc2[m], c=col, s=55, alpha=0.88, edgecolors="white", linewidths=0.6, label=f"{ct} (n={m.sum()})")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}%)", fontsize=9.5)
        ax.set_xlabel(f"PC1 ({var[0]:.1f}%)" if r == 3 else "")
        ax.text(0.03, 0.96, f"PERMANOVA Center\nR² = {r2_ctr:.3f}, p = {p_ctr:.3f} ({r2_ctr/max(r2_sub,1e-6):.1f}× subtype)", transform=ax.transAxes,
                va="top", ha="left", fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e1", ec="#d4ac0d", alpha=0.92))
        if r == 0:
            ax.set_title("Colored by Study Center (Confounding Check)", fontweight="bold", fontsize=11.5, pad=8)
            ax.legend(fontsize=7.8, loc="lower right", frameon=True)

    pd.DataFrame(stats_rows).to_csv(COMP / "cohort70_permanova_pca_summary.csv", index=False)
    fig.suptitle("Cohort-70 CLR-PCA Across All 4 Sequence Processors — Disease Subtype vs Study Center (n = 70, ≥10% Prev.)",
                 fontsize=13.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = OUT / "bench_04_pca_cohort70_all_pipelines.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")
    print(pd.DataFrame(stats_rows).to_string(index=False))


# ---------------------------------------------------------------------------
# Plot 2: Mock-12 Genus Confusion Matrices & 11-Genus Detection Matrix
# ---------------------------------------------------------------------------
def plot_mock_confusion():
    exp_df = pd.read_csv(REPO / "mock data/source/taxonomy.tsv", sep="\t")
    expected = sorted({str(x).strip().split()[0].lower() for x in exp_df["Taxonomy"].dropna()})
    runs = [
        ("DADA2 (Trimmed)", "dada2_trimmed"),
        ("DADA2 (Trimmomatic)", "dada2_trimmomatic"),
        ("Mothur (Trimmed)", "mothur_trimmed"),
        ("Mothur (Trimmomatic)", "mothur_trimmomatic"),
        ("UNOISE3 (Trimmed)", "unoise3_trimmed"),
        ("UNOISE3 (Trimmomatic)", "unoise3_trimmomatic"),
    ]

    def norm_g(v):
        if pd.isna(v): return ""
        s = str(v).strip().replace("g__", "").lower()
        if s in ("", "na", "nan", "none", "unclassified", "unassigned") or s.endswith("_unclassified"):
            return ""
        return SYNONYMS.get(s, s)

    # Gather union of all predicted genera for TN calculation in confusion matrix
    all_pred_union = set()
    pred_map = {}
    for label, key in runs:
        for db in ("SILVA", "GTDB"):
            df = pd.read_csv(MOCK_TAX / f"{key}_{db}.tsv", sep="\t")
            gcol = next(c for c in df.columns if c.lower() == "genus")
            gs = {norm_g(v) for v in df[gcol]} - {""}
            pred_map[(label, db)] = gs
            all_pred_union |= gs
    universe = sorted(set(expected) | all_pred_union)

    fig = plt.figure(figsize=(17.5, 10.5))
    gs_grid = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.35], hspace=0.42, wspace=0.28)

    # Top row: 4 representative 2x2 genus-level confusion matrices (SILVA v138.2)
    top_runs = [
        ("DADA2 (Trimmed) — SILVA", ("DADA2 (Trimmed)", "SILVA")),
        ("DADA2 (Trimmomatic) — SILVA", ("DADA2 (Trimmomatic)", "SILVA")),
        ("Mothur (Trimmed) — SILVA", ("Mothur (Trimmed)", "SILVA")),
        ("UNOISE3 (Trimmed) — SILVA", ("UNOISE3 (Trimmed)", "SILVA")),
    ]
    for i, (title, k) in enumerate(top_runs):
        ax = fig.add_subplot(gs_grid[0, i])
        pred = pred_map[k]
        tp = len(pred & set(expected))
        fp = len(pred - set(expected))
        fn = len(set(expected) - pred)
        tn = len(set(universe) - (pred | set(expected)))
        mat = np.array([[tp, fn], [fp, tn]])
        lbls = np.array([[f"TP\n{tp}", f"FN\n{fn}"], [f"FP\n{fp}", f"TN*\n{tn}"]])
        sns.heatmap(mat, ax=ax, annot=lbls, fmt="", cmap="Blues", cbar=False,
                    xticklabels=["Pred: Present", "Pred: Absent"],
                    yticklabels=["True: Present", "True: Absent"],
                    annot_kws={"size": 11, "weight": "bold"}, linewidths=1.5, linecolor="white")
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)

    # Bottom row: 11 Expected Mock-12 Genera Detection Heatmap across all 12 run × DB combos
    ax_b = fig.add_subplot(gs_grid[1, :])
    col_labels = []
    det = np.zeros((len(expected), len(runs) * 2), dtype=int)
    c_idx = 0
    for label, _ in runs:
        for db in ("SILVA", "GTDB"):
            lbl_nl = label.replace(" (", "\n(")
            col_labels.append(f"{lbl_nl}\n[{db}]")
            pred = pred_map[(label, db)]
            for r_idx, g in enumerate(expected):
                det[r_idx, c_idx] = 1 if g in pred else 0
            c_idx += 1

    det_df = pd.DataFrame(det, index=[g.capitalize() for g in expected], columns=col_labels)
    cmap = matplotlib.colors.ListedColormap(["#FDEBD0", "#1E8449"])
    sns.heatmap(det_df, ax=ax_b, cmap=cmap, cbar=False, linewidths=1.0, linecolor="white",
                annot=np.where(det == 1, "✓", "✗"), fmt="", annot_kws={"size": 11, "weight": "bold", "color": "white"})
    # Recolor text for missed cells for readability
    for text in ax_b.texts:
        if text.get_text() == "✗":
            text.set_color("#B03A2E")
    ax_b.set_title("Per-Genus Detection Matrix: 11 Expected Mock-12 Genera Across All 12 Pipeline × Trim × Taxonomy Combinations (Synonym-Aware)",
                   fontsize=11.5, fontweight="bold", pad=10)
    ax_b.set_xticklabels(col_labels, fontsize=7.8, rotation=0)
    ax_b.set_yticklabels([g.capitalize() for g in expected], fontsize=9.8, style="italic", rotation=0)

    fig.suptitle("Area B — Mock-12 Ground-Truth Genus Confusion Matrices & Per-Genus Recovery", fontsize=14, fontweight="bold", y=1.01)
    fig.text(0.5, -0.015, "*TN counts genera absent from Mock-12 among the union of all genera called by any pipeline×DB (n = " + str(len(universe)) + " total genera).", ha="center", fontsize=8.5, color="#555")
    out = OUT / "bench_05_mock12_confusion_matrices.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 3: Clustered Cohort-70 Top 25 Genera Heatmap (Subtype & Center bars)
# ---------------------------------------------------------------------------
def plot_top25_heatmap(meta: pd.DataFrame):
    cnt = load_counts("dada2", meta)
    tax = pd.read_csv(WIN / "DADA2_taxonomy_SILVA.tsv", sep="\t")
    id_col = tax.columns[0]
    g_col = next(c for c in tax.columns if c.lower() == "genus")
    tax = tax.set_index(id_col)
    genus_series = tax.reindex(cnt.index)[g_col].fillna("Unclassified").astype(str).str.strip()
    genus_series = genus_series.replace({"": "Unclassified", "NA": "Unclassified", "nan": "Unclassified"})
    g_cnt = cnt.groupby(genus_series).sum()
    if "Unclassified" in g_cnt.index:
        g_cnt = g_cnt.drop("Unclassified")
    # Top 25 by mean relative abundance
    rel = g_cnt.div(g_cnt.sum(axis=0).replace(0, 1), axis=1)
    top25 = rel.mean(axis=1).sort_values(ascending=False).head(25).index.tolist()
    sub = np.log10(rel.loc[top25] * 100.0 + 0.01)
    # Z-score per genus
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, 1), axis=0).clip(-2.5, 2.5)

    # Sort samples by subtype then center for immediate biological/confounding readability
    order = meta.sort_values(["subtype", "center"]).index.tolist()
    z = z[order]
    m_ord = meta.loc[order]

    # Cluster genera rows
    row_ord = leaves_list(linkage(z.values, method="ward"))
    z = z.iloc[row_ord]

    fig = plt.figure(figsize=(17.5, 9.5))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.07, 0.07, 1.0], hspace=0.03)

    ax_st = fig.add_subplot(gs[0])
    st_arr = np.array([[list(SUBTYPE_COLORS.keys()).index(v) for v in m_ord["subtype"]]])
    ax_st.imshow(st_arr, aspect="auto", cmap=matplotlib.colors.ListedColormap(list(SUBTYPE_COLORS.values())), interpolation="nearest")
    ax_st.set_xticks([]); ax_st.set_yticks([0]); ax_st.set_yticklabels(["Subtype"], fontsize=9, fontweight="bold")
    for sp in ax_st.spines.values(): sp.set_visible(False)

    ax_ct = fig.add_subplot(gs[1])
    ct_arr = np.array([[list(CENTER_COLORS.keys()).index(v) for v in m_ord["center"]]])
    ax_ct.imshow(ct_arr, aspect="auto", cmap=matplotlib.colors.ListedColormap(list(CENTER_COLORS.values())), interpolation="nearest")
    ax_ct.set_xticks([]); ax_ct.set_yticks([0]); ax_ct.set_yticklabels(["Center"], fontsize=9, fontweight="bold")
    for sp in ax_ct.spines.values(): sp.set_visible(False)

    ax_hm = fig.add_subplot(gs[2])
    sns.heatmap(z, ax=ax_hm, cmap="RdBu_r", center=0, vmin=-2.5, vmax=2.5,
                xticklabels=False, yticklabels=True,
                cbar_kws={"label": "Row Z-score (log₁₀ % rel. abund.)", "shrink": 0.8, "pad": 0.015})
    ax_hm.set_yticklabels(z.index, fontsize=9.2, style="italic")
    ax_hm.set_xlabel("Samples (n = 70, sorted by Disease Subtype then Study Center)", fontweight="bold", fontsize=10.5)

    handles = [Patch(facecolor=c, label=SUBTYPE_LABELS[k]) for k, c in SUBTYPE_COLORS.items()] + \
              [Patch(facecolor=c, label=k) for k, c in CENTER_COLORS.items()]
    fig.legend(handles=handles, loc="upper center", ncol=7, frameon=True, bbox_to_anchor=(0.5, 0.99), fontsize=8.5)
    fig.suptitle("Cohort-70 Top 25 Genera Relative Abundance Heatmap (DADA2 + SILVA v138.2, Z-scored)", fontsize=14, fontweight="bold", y=1.04)
    out = OUT / "bench_06_top25_genera_heatmap.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 4: Alpha Diversity Across All 4 Pipelines
# ---------------------------------------------------------------------------
def plot_alpha(meta: pd.DataFrame):
    rows = []
    for label, key in PIPELINES:
        cnt = load_counts(key, meta)
        for sid in meta.index:
            v = cnt[sid].values.astype(float)
            s = v.sum()
            p = v[v > 0] / s if s > 0 else np.array([1.0])
            obs = int((v > 0).sum())
            shannon = float(-np.sum(p * np.log(p)))
            simpson = float(1.0 - np.sum(p ** 2))
            rows.append({"pipeline": label, "sample_id": sid, "subtype": meta.loc[sid, "subtype"],
                         "Observed": obs, "Shannon": shannon, "Simpson": simpson})
    adf = pd.DataFrame(rows)
    adf.to_csv(COMP / "cohort70_alpha_diversity_all_pipelines.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    order = ["Control", "Crohns", "Ulcerative_colitis"]
    pal = [SUBTYPE_COLORS[k] for k in order]
    for ax, metric in zip(axes, ["Observed", "Shannon", "Simpson"]):
        sns.boxplot(data=adf, x="pipeline", y=metric, hue="subtype", hue_order=order, palette=pal, ax=ax, showfliers=False)
        ax.set_title(f"{metric} Diversity", fontsize=11.5, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel(metric, fontweight="bold")
        if metric != "Simpson":
            ax.get_legend().remove()
        else:
            h, _ = ax.get_legend_handles_labels()
            ax.legend(h, [SUBTYPE_LABELS[k] for k in order], loc="lower left", fontsize=8.3, frameon=True)
        # Annotate Kruskal-Wallis p per pipeline
        ymax = adf[metric].max()
        for i, (label, _) in enumerate(PIPELINES):
            sub = adf[adf["pipeline"] == label]
            grps = [sub[sub["subtype"] == g][metric].values for g in order]
            _, pv = kruskal(*grps)
            ax.text(i, ymax * 1.03, f"KW p={pv:.3g}", ha="center", va="bottom", fontsize=7.6, color="#333")
        ax.set_ylim(top=ymax * 1.12)

    fig.suptitle("Alpha Diversity Comparison Across All 4 Sequence Processors (Cohort-70: Control vs CD vs UC)", fontsize=13.5, fontweight="bold", y=1.03)
    plt.tight_layout()
    out = OUT / "bench_07_alpha_diversity.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 5: Beta-Diversity (Bray-Curtis) Concordance Matrix
# ---------------------------------------------------------------------------
def plot_beta_concordance(meta: pd.DataFrame):
    dists = {}
    labels = [p[0] for p in PIPELINES]
    for label, key in PIPELINES:
        cnt = load_counts(key, meta)
        rel = cnt.div(cnt.sum(axis=0).replace(0, 1), axis=1).T.values
        dists[label] = pdist(rel, metric="braycurtis")  # condensed upper triangle

    n = len(labels)
    rmat = np.eye(n)
    for i in range(n):
        for j in range(n):
            if i != j:
                r, _ = pearsonr(dists[labels[i]], dists[labels[j]])
                rmat[i, j] = r

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.0, 1.2]})
    sns.heatmap(pd.DataFrame(rmat, index=labels, columns=labels), ax=axes[0], annot=True, fmt=".3f",
                cmap="YlGnBu", vmin=0.75, vmax=1.0, square=True, linewidths=1.0, linecolor="white",
                cbar_kws={"label": "Mantel-style Pearson r"}, annot_kws={"size": 11, "weight": "bold"})
    axes[0].set_title("Pairwise Bray-Curtis Concordance\n(2,415 sample pairs)", fontsize=11.5, fontweight="bold", pad=8)

    # Scatter: DADA2 vs UNOISE3 & DADA2 vs Mothur Bray-Curtis distances
    d_dad = dists["DADA2"]
    axes[1].scatter(d_dad, dists["UNOISE3"], s=8, alpha=0.25, color="#7D3C98", label=f"UNOISE3 (r={pearsonr(d_dad, dists['UNOISE3'])[0]:.3f})", rasterized=True)
    axes[1].scatter(d_dad, dists["Mothur"], s=8, alpha=0.25, color="#117A65", label=f"Mothur (r={pearsonr(d_dad, dists['Mothur'])[0]:.3f})", rasterized=True)
    axes[1].scatter(d_dad, dists["Deblur"], s=8, alpha=0.25, color="#D68910", label=f"Deblur (r={pearsonr(d_dad, dists['Deblur'])[0]:.3f})", rasterized=True)
    axes[1].plot([0, 1], [0, 1], "--", color="#222", linewidth=1.0)
    axes[1].set_xlabel("DADA2 Bray-Curtis Dissimilarity", fontweight="bold")
    axes[1].set_ylabel("Other Pipeline Bray-Curtis Dissimilarity", fontweight="bold")
    axes[1].set_title("Sample-Pair Dissimilarity Agreement vs DADA2", fontsize=11.5, fontweight="bold", pad=8)
    axes[1].legend(frameon=True, fontsize=9, loc="lower right", markerscale=2.5)

    fig.suptitle("Cross-Pipeline Beta-Diversity Stability (Cohort-70, Bray-Curtis Dissimilarity)", fontsize=13.5, fontweight="bold", y=1.03)
    plt.tight_layout()
    out = OUT / "bench_08_beta_diversity_concordance.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


# ---------------------------------------------------------------------------
# Plot 6: Master Benchmarking Summary Scorecard Heatmap
# ---------------------------------------------------------------------------
def plot_master_scorecard():
    seq = pd.read_csv(STD / "cohort_70_sequence_processing_summary.csv")
    seq["label"] = seq["sequence_method"].str.lower().map({k.lower(): k for k, _ in PIPELINES})
    seq = seq.set_index("label")

    mock_seq = pd.read_csv(COMP / "mock12_full_depth_recovery.csv")
    mock_tax = pd.read_csv(COMP / "mock12_taxonomy_accuracy.csv")
    c48 = pd.read_csv(WIN / "combinations_48_summary.csv")

    labels = ["DADA2", "Mothur", "Deblur", "UNOISE3"]
    raw_dict = {
        "Cohort-70 Retention (%)": [seq.loc[m, "retention_from_trimmed_pct"] for m in labels],
        "Cohort-70 ≥10% Prev. Features": [seq.loc[m, "features_ge10pct_prevalence"] for m in labels],
        "Mock-12 Exact Read Recovery (%)": [
            float(mock_seq[mock_seq["run"] == f"{m} (Trimmed)"]["pct_reads_exact"].iloc[0]) if m != "Deblur" else np.nan
            for m in labels
        ],
        "Mock-12 Exact Feature Ratio (%)": [
            100.0 * float(mock_seq[mock_seq["run"] == f"{m} (Trimmed)"]["exact"].iloc[0]) /
            float(mock_seq[mock_seq["run"] == f"{m} (Trimmed)"]["features"].iloc[0]) if m != "Deblur" else np.nan
            for m in labels
        ],
        "Mock-12 Genus F1 (SILVA)": [
            float(mock_tax[(mock_tax["run"] == f"{m} (Trimmed)") & (mock_tax["database"] == "SILVA v138.2")]["syn_f1"].iloc[0]) if m != "Deblur" else np.nan
            for m in labels
        ],
        "Mock-12 Genus F1 (GTDB)": [
            float(mock_tax[(mock_tax["run"] == f"{m} (Trimmed)") & (mock_tax["database"] == "GTDB r232")]["syn_f1"].iloc[0]) if m != "Deblur" else np.nan
            for m in labels
        ],
        "Mock-12 Read-Wt. Genus Acc. (%)": [
            float(mock_tax[(mock_tax["run"] == f"{m} (Trimmed)") & (mock_tax["database"] == "SILVA v138.2")]["syn_tp_reads_pct"].iloc[0]) if m != "Deblur" else np.nan
            for m in labels
        ],
        "DA q-Value Sig. Hits (SILVA sum)": [
            float(c48[(c48["sequence_method"] == m) & (c48["taxonomy"] == "SILVA") & (c48["da_method"] != "LEfSe")]["significant"].sum())
            for m in labels
        ],
        "LEfSe Clades (SILVA)": [
            float(c48[(c48["sequence_method"] == m) & (c48["taxonomy"] == "SILVA") & (c48["da_method"] == "LEfSe")]["significant"].sum())
            for m in labels
        ],
    }
    raw_df = pd.DataFrame(raw_dict, index=labels).T

    # Row-wise min-max normalization [0, 1] for visual comparison
    norm_df = raw_df.copy()
    for idx in raw_df.index:
        vals = raw_df.loc[idx].astype(float)
        mn, mx = np.nanmin(vals), np.nanmax(vals)
        norm_df.loc[idx] = (vals - mn) / (mx - mn) if mx > mn else 0.5

    annot = np.empty(raw_df.shape, dtype=object)
    for i, rname in enumerate(raw_df.index):
        for j, cname in enumerate(raw_df.columns):
            v = raw_df.iloc[i, j]
            if pd.isna(v):
                annot[i, j] = "N/S"
            elif rname.endswith("(%)"):
                annot[i, j] = f"{v:.2f}%"
            elif "F1" in rname:
                annot[i, j] = f"{v:.3f}"
            else:
                annot[i, j] = f"{int(v)}"

    fig, ax = plt.subplots(figsize=(11.5, 6.8))
    ax.set_facecolor("#EAECEE")
    sns.heatmap(norm_df.astype(float), ax=ax, annot=annot, fmt="", cmap="YlGn",
                vmin=0, vmax=1, linewidths=1.2, linecolor="white",
                cbar_kws={"label": "Relative Row Score (0 = lowest, 1 = highest)"},
                annot_kws={"size": 10.5, "weight": "bold"})
    # Ensure NaN cells visibly display N/S
    for i in range(raw_df.shape[0]):
        for j in range(raw_df.shape[1]):
            if pd.isna(raw_df.iloc[i, j]):
                ax.text(j + 0.5, i + 0.5, "N/S", ha="center", va="center",
                        fontsize=10.5, fontweight="bold", color="#566573")
    ax.set_title("MicrobiomePilot — Master Benchmarking Summary Scorecard (Cohort-70 & Mock-12)", fontsize=13.5, fontweight="bold", pad=12)
    ax.set_xlabel("Sequence Processor", fontweight="bold", fontsize=11)
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelsize=11)
    ax.tick_params(axis="y", labelsize=9.8, rotation=0)
    fig.text(0.5, -0.02, "N/S = NOT_SUPPORTED (fresh Deblur Mock-12 requires isolated legacy Python 3.8 CLI). Values inside cells show raw verified metrics.", ha="center", fontsize=8.5, color="#555")
    plt.tight_layout()
    out = OUT / "bench_09_master_benchmark_scorecard.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    meta = load_meta()
    plot_pca_grid(meta)
    plot_mock_confusion()
    plot_top25_heatmap(meta)
    plot_alpha(meta)
    plot_beta_concordance(meta)
    plot_master_scorecard()
    print("ALL 6 NEW SYNTHESIS & BENCHMARK PLOTS GENERATED!")


if __name__ == "__main__":
    main()
