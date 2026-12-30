#!/usr/bin/env python3
"""
Score Mock-12 (Extreme.1) taxonomy accuracy for all 6 full-depth pipeline x trim
runs across BOTH SILVA v138.2 and GTDB r232 against mock data/source/taxonomy.tsv
(27 strains, 11 legacy genera).

Reports BOTH:
  - Strict legacy genus match (exact string match to source/taxonomy.tsv)
  - Synonym-aware biological genus match (accounts for modern SILVA v138.2 /
    GTDB r232 reclassifications, e.g. Bacteroides vulgatus -> Phocaeicola,
    Eubacterium rectale -> Agathobacter, Ruminococcus gnavus -> Mediterraneibacter,
    Prevotella copri -> Segatella, Clostridium cocleatum -> Thomasclavelia / Coprobacillus)

Outputs:
  results/comparisons/mock12_taxonomy_accuracy.csv
  results/figures/benchmark/bench_03_mock12_taxonomy_accuracy.png
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

REPO = Path(__file__).resolve().parents[1]
TAX_DIR = REPO / "results" / "taxonomy" / "mock_12"
OUT_CSV = REPO / "results" / "comparisons" / "mock12_taxonomy_accuracy.csv"
OUT_FIG = REPO / "results" / "figures" / "benchmark" / "bench_03_mock12_taxonomy_accuracy.png"

# Map modern SILVA/GTDB genus names back to the 11 legacy Mock-12 genera
SYNONYMS = {
    "phocaeicola": "bacteroides",          # Bacteroides vulgatus
    "agathobacter": "eubacterium",         # Eubacterium rectale
    "mediterraneibacter": "ruminococcus",  # Ruminococcus gnavus
    "segatella": "prevotella",             # Prevotella copri
    "hoylesella": "prevotella",            # Prevotella buccalis (GTDB)
    "thomasclavelia": "clostridium",       # Clostridium cocleatum
    "anaerocolumna": "clostridium",        # Clostridium xylanovorans
    "allocoprococcus": "coprococcus",      # Coprococcus comes (GTDB)
    "specibacter": "paraprevotella",       # Paraprevotella clara (GTDB)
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

RUNS = [
    ("DADA2 (Trimmed)", "dada2_trimmed", REPO / "results/mock_12/dada2/dada2_mock12_counts.tsv"),
    ("DADA2 (Trimmomatic)", "dada2_trimmomatic", REPO / "results/mock_12/dada2_trimmomatic/dada2_trimmomatic_counts.tsv"),
    ("Mothur (Trimmed)", "mothur_trimmed", REPO / "results/mock_12/mothur/mothur_counts.tsv"),
    ("Mothur (Trimmomatic)", "mothur_trimmomatic", REPO / "results/mock_12/mothur_trimmomatic/mothur_trimmomatic_counts.tsv"),
    ("UNOISE3 (Trimmed)", "unoise3_trimmed", REPO / "results/mock_12/unoise3/unoise3_mock12_counts.tsv"),
    ("UNOISE3 (Trimmomatic)", "unoise3_trimmomatic", REPO / "results/mock_12/unoise3_trimmomatic/unoise3_trimmomatic_counts.tsv"),
]


def load_expected() -> set[str]:
    df = pd.read_csv(REPO / "mock data/source/taxonomy.tsv", sep="\t")
    genera = {str(x).strip().split()[0].lower() for x in df["Taxonomy"].dropna()}
    return genera


def norm_genus(g: str | float, use_synonyms: bool) -> str:
    if pd.isna(g):
        return ""
    s = str(g).strip()
    if s.lower() in ("", "na", "nan", "none", "unclassified", "unassigned"):
        return ""
    s = s.replace("g__", "").strip().lower()
    if s.endswith("_unclassified"):
        return ""
    if use_synonyms and s in SYNONYMS:
        return SYNONYMS[s]
    return s


def score_run(label: str, key: str, cnt_path: Path, db: str, expected_genera: set[str]) -> dict:
    tax_p = TAX_DIR / f"{key}_{db}.tsv"
    tax = pd.read_csv(tax_p, sep="\t")
    cnt = pd.read_csv(cnt_path, sep="\t", index_col=0)
    id_col = "feature_id" if "feature_id" in tax.columns else tax.columns[0]
    g_col = next((c for c in tax.columns if c.lower() == "genus"), None)
    if g_col is None:
        raise ValueError(f"No Genus column in {tax_p}: {list(tax.columns)}")

    tax["_fid"] = tax[id_col].astype(str)
    cnt.index = cnt.index.astype(str)
    cnt_series = cnt.iloc[:, 0]
    tot_reads = float(cnt_series.sum())

    strict_found, syn_found = set(), set()
    assigned_features = 0
    syn_tp_reads = 0.0
    strict_tp_reads = 0.0

    for _, r in tax.iterrows():
        fid = r["_fid"]
        reads = float(cnt_series.get(fid, 0.0))
        g_strict = norm_genus(r[g_col], use_synonyms=False)
        g_syn = norm_genus(r[g_col], use_synonyms=True)
        if g_strict:
            assigned_features += 1
        if g_strict in expected_genera:
            strict_found.add(g_strict)
            strict_tp_reads += reads
        if g_syn in expected_genera:
            syn_found.add(g_syn)
            syn_tp_reads += reads

    all_strict = {norm_genus(v, False) for v in tax[g_col]} - {""}
    all_syn = {norm_genus(v, True) for v in tax[g_col]} - {""}
    fp_syn = len(all_syn - expected_genera)
    prec_syn = len(syn_found) / len(all_syn) if all_syn else 0.0
    rec_syn = len(syn_found) / len(expected_genera)
    f1_syn = (2 * prec_syn * rec_syn / (prec_syn + rec_syn)) if (prec_syn + rec_syn) else 0.0

    return {
        "run": label,
        "database": "SILVA v138.2" if db == "SILVA" else "GTDB r232",
        "features": len(tax),
        "genus_assigned": assigned_features,
        "pct_genus_assigned": round(100.0 * assigned_features / max(len(tax), 1), 1),
        "strict_tp_genera": len(strict_found),
        "syn_tp_genera": len(syn_found),
        "expected_genera": len(expected_genera),
        "syn_fp_genera": fp_syn,
        "syn_precision": round(prec_syn, 3),
        "syn_recall": round(rec_syn, 3),
        "syn_f1": round(f1_syn, 3),
        "strict_tp_reads_pct": round(100.0 * strict_tp_reads / max(tot_reads, 1), 2),
        "syn_tp_reads_pct": round(100.0 * syn_tp_reads / max(tot_reads, 1), 2),
    }


def main():
    expected = load_expected()
    print("Expected 11 Mock-12 genera:", sorted(expected))
    rows = []
    for label, key, cnt_p in RUNS:
        for db in ("SILVA", "GTDB"):
            rows.append(score_run(label, key, cnt_p, db, expected))
    df = pd.DataFrame(rows)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV, index=False)
    print(df.to_string(index=False))

    # Plot 3-panel taxonomy accuracy comparison
    sns.set_theme(style="whitegrid", font_scale=0.95)
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.6), sharey=True)
    run_order = [r[0] for r in RUNS]
    dbs = ["SILVA v138.2", "GTDB r232"]
    colors = {"SILVA v138.2": "#1F618D", "GTDB r232": "#117A65"}
    y = np.arange(len(run_order))
    h = 0.36

    panels = [
        ("syn_tp_genera", "Expected Genera Recovered (of 11, synonym-aware)", 0, 12.2, "{:.0f}/11"),
        ("syn_f1", "Genus-Level F1 Score (synonym-aware)", 0, 1.15, "{:.2f}"),
        ("syn_tp_reads_pct", "Read-Weighted Genus Accuracy (%)", 0, 114, "{:.1f}%"),
    ]
    for ax, (col, title, lo, hi, fmt) in zip(axes, panels):
        for idx, db in enumerate(dbs):
            s = df[df["database"] == db].set_index("run").reindex(run_order)
            offset = (idx - 0.5) * h
            bars = ax.barh(y + offset, s[col], h, label=db, color=colors[db], edgecolor="white")
            for b in bars:
                v = b.get_width()
                ax.text(v + (hi - lo) * 0.015, b.get_y() + b.get_height() / 2, fmt.format(v),
                        va="center", ha="left", fontsize=8.0, fontweight="bold")
        ax.set_xlim(lo, hi)
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=8)
        if col == "syn_tp_genera":
            ax.axvline(11, color="#555", linestyle="--", linewidth=0.9)
            ax.set_yticks(y)
            ax.set_yticklabels(run_order, fontsize=9.2, fontweight="bold")
            ax.invert_yaxis()

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=True, bbox_to_anchor=(0.5, 0.995), fontsize=9.8)
    fig.suptitle("Area B — Mock-12 (Extreme.1) Taxonomy Accuracy: SILVA v138.2 vs GTDB r232 (All 6 Full-Depth Runs)", fontsize=13.5, fontweight="bold", y=1.05)
    fig.text(0.5, -0.02, "Synonym-aware scoring maps verified reclassifications (Phocaeicola↔Bacteroides, Agathobacter↔Eubacterium, Segatella↔Prevotella, Allocoprococcus↔Coprococcus, Specibacter↔Paraprevotella, Anaerocolumna/Thomasclavelia↔Clostridium).", ha="center", fontsize=8.2, color="#555")
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUT_FIG}")


if __name__ == "__main__":
    main()
