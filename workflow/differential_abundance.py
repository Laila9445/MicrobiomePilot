"""Unified Differential-Abundance Runner & Standardizer Across All 6 Methods.

Implements Brief Sections 7, 8.C, 9 & 12:
1. **Primary 48-Combination Grid** (``4 Denoisers x 2 Taxonomies x 6 DA Tools``,
   Pooled ``IBD [50]`` vs ``Control [20]``, ``10%`` prevalence filter):
   * **5 Feature-Level Count Methods** (``ALDEx2``, ``ANCOM-BC2``, ``MaAsLin2``,
     ``LinDA``, ``DESeq2``): Executes each method once per denoiser (``4 x 5 = 20``
     statistical runs) on raw integer counts, caches native outputs, and annotates
     each with both ``SILVA v138.2`` and ``GTDB r232`` (``20 x 2 = 40`` combinations)
     plus links every feature to its 230-bp 5' amplicon prefix.
   * **1 Clade-Hierarchy Method** (``LEfSe`` via ``part_3/lefse/LEfSe.R`` &
     ``lefser::lefserClades``): Executes across all ``4 x 2 = 8`` combinations
     using full ``Kingdom..Genus`` hierarchy (``40 + 8 = 48`` combinations).
2. **Genus-Aggregated Tier** (``4 Denoisers x 2 Taxonomies x 5 Count Methods = 40``
   runs + ``8`` LEfSe Genus slices = ``48`` Genus-level standardized tables):
   Enables direct cross-denoiser, cross-taxonomy Genus biomarker concordance.
3. **Covariate & Subtype Sensitivity Tier**:
   Runs ``unadjusted`` vs ``age + sex`` vs ``age + sex + center`` and 3-group
   ``Crohns vs Control`` / ``Ulcerative_colitis vs Control`` models across
   ``ANCOM-BC2``, ``MaAsLin2``, ``LinDA``, and ``DESeq2`` for Area C.4
   Vibration-of-Effects & Eta-squared variance partitioning.
"""
from __future__ import annotations

import math
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from . import config
from .cache_manager import StepResult, run_cached

SLUG_MAP = {"DADA2": "dada2", "Mothur": "mothur", "Deblur": "deblur", "UNOISE3": "unoise3"}
DA_SLUG = {
    "ALDEx2": "aldex2",
    "LEfSe": "lefse",
    "ANCOM-BC2": "ancombc2",
    "MaAsLin2": "maaslin2",
    "LinDA": "linda",
    "DESeq2": "deseq2",
}


def _signed_log10p(effect: pd.Series, pval: pd.Series) -> pd.Series:
    eff = pd.to_numeric(effect, errors="coerce").fillna(0.0)
    pv = pd.to_numeric(pval, errors="coerce").clip(lower=1e-300, upper=1.0).fillna(1.0)
    return np.sign(eff) * (-np.log10(pv))


def _direction(effect: pd.Series) -> pd.Series:
    eff = pd.to_numeric(effect, errors="coerce")
    return np.where(eff > 0, "IBD", np.where(eff < 0, "Control", "Zero"))


def _exec_r(cmd: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8") as lf:
        proc = subprocess.run(cmd, cwd=str(config.REPO_ROOT), stdout=lf, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-35:])
        raise RuntimeError(f"Command failed ({' '.join(cmd[:3])}):\n{tail}")


def run_single_count_da(da_method: str, seq_method: str, counts_tsv: Path,
                        meta_csv: Path, out_dir: Path, analysis: str = "unadjusted",
                        is_genus: bool = False) -> Path:
    """Invoke the teammate's fixed R script for one count-based DA method."""
    rscript = config.tool("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found")
    if out_dir.exists():
        shutil.rmtree(out_dir)

    if da_method == "ALDEx2":
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            rscript,
            str(config.REPO_ROOT / "part_3" / "aldex2" / "01_aldex2_pipeline.R"),
            "--sequence-method", seq_method.upper(),
            "--feature-type", "GENUS" if is_genus else ("OTU" if seq_method == "Mothur" else "ASV"),
            "--input-format", "FEATURES_BY_SAMPLES_CSV",
            "--counts", str(counts_tsv),
            "--metadata", str(meta_csv),
            "--prevalence", str(config.PREVALENCE),
            "--out", str(out_dir),
        ]
        _exec_r(cmd, out_dir / "runner_wrapper.log")
        # Remove bulky .rds Monte Carlo objects after CSV export
        for rds in (out_dir / "native").glob("*.rds"):
            rds.unlink(missing_ok=True)
        return out_dir / "standardized_results.csv"

    if da_method == "ANCOM-BC2":
        mode = "unadjusted_all" if analysis == "unadjusted" else analysis
        cmd = [
            rscript,
            str(config.REPO_ROOT / "part_3" / "ancombc2" / "run_ancombc2.R"),
            "--counts", str(counts_tsv),
            "--metadata", str(meta_csv),
            "--out", str(out_dir),
            "--analysis", mode,
            "--prevalence", str(config.PREVALENCE),
            "--p-adjust", "holm",
        ]
        _exec_r(cmd, out_dir.parent / f"{out_dir.name}_ancombc2.log")
        (out_dir / "ancombc2_result.rds").unlink(missing_ok=True)
        return out_dir / "ancombc2_main_results.csv"

    if da_method == "MaAsLin2":
        mode = "unadjusted_all" if analysis == "unadjusted" else analysis
        cmd = [
            rscript,
            str(config.REPO_ROOT / "part_3" / "maaslin2" / "run_maaslin2.R"),
            "--counts", str(counts_tsv),
            "--metadata", str(meta_csv),
            "--out", str(out_dir),
            "--analysis", mode,
            "--prevalence", str(config.PREVALENCE),
        ]
        _exec_r(cmd, out_dir.parent / f"{out_dir.name}_maaslin2.log")
        return out_dir / "maaslin2_results_with_original_ids.tsv"

    if da_method == "LinDA":
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            rscript,
            str(config.REPO_ROOT / "part_4" / "linda" / "run_linda.R"),
            "--counts", str(counts_tsv),
            "--metadata", str(meta_csv),
            "--out", str(out_dir),
            "--analysis", analysis,
            "--prevalence", str(config.PREVALENCE),
        ]
        _exec_r(cmd, out_dir / "runner_wrapper.log")
        return out_dir / "linda_summary.csv"

    if da_method == "DESeq2":
        out_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            rscript,
            str(config.REPO_ROOT / "part_4" / "deseq2" / "run_deseq2.R"),
            "--counts", str(counts_tsv),
            "--metadata", str(meta_csv),
            "--out", str(out_dir),
            "--analysis", analysis,
            "--prevalence", str(config.PREVALENCE),
        ]
        _exec_r(cmd, out_dir / "runner_wrapper.log")
        (out_dir / "normalized_counts.csv").unlink(missing_ok=True)
        return out_dir / "DESeq2_summary.txt"

    raise ValueError(f"Unknown count DA method: {da_method}")


def parse_native_count_da(da_method: str, out_dir: Path, target_contrast: str = "IBD") -> pd.DataFrame:
    """Parse a count-based DA run into the common standardized schema."""
    if da_method == "ALDEx2":
        tests = pd.read_csv(out_dir / "native" / "aldex2_native_tests.csv", index_col=0)
        effs = pd.read_csv(out_dir / "native" / "aldex2_native_effects.csv", index_col=0)
        df = tests.join(effs)
        df.index.name = "feature_id"
        df = df.reset_index()
        # Primary ALDEx2 q-value per Brief Page 10: wi.eBH (Wilcoxon BH) & we.eBH (Welch BH)
        p_raw = np.minimum(df["wi.ep"], df["we.ep"])
        q_val = df["wi.eBH"]
        out = pd.DataFrame({
            "feature_id": df["feature_id"].astype(str),
            "effect_size": df["effect"].astype(float),
            "effect_metric": "ALDEx2_CLR_effect",
            "secondary_effect": df["diff.btw"].astype(float),
            "p_value": df["wi.ep"].astype(float),
            "q_value": q_val.astype(float),
            "q_value_welch": df["we.eBH"].astype(float),
            "significant": (df["wi.eBH"] < config.ALPHA) | (df["we.eBH"] < config.ALPHA),
            "significant_primary": df["wi.eBH"] < config.ALPHA,
        })

    elif da_method == "ANCOM-BC2":
        df = pd.read_csv(out_dir / "ancombc2_main_results.csv")
        col_suf = f"group{target_contrast}"
        out = pd.DataFrame({
            "feature_id": df["taxon"].astype(str),
            "effect_size": pd.to_numeric(df[f"lfc_{col_suf}"], errors="coerce"),
            "effect_metric": "ANCOMBC2_bias_corrected_LFC",
            "secondary_effect": pd.to_numeric(df[f"W_{col_suf}"], errors="coerce"),
            "p_value": pd.to_numeric(df[f"p_{col_suf}"], errors="coerce"),
            "q_value": pd.to_numeric(df[f"q_{col_suf}"], errors="coerce"),
            "passed_ss": df[f"passed_ss_{col_suf}"].astype(bool),
            "significant": df[f"diff_robust_{col_suf}"].astype(bool),
            "significant_primary": df[f"diff_robust_{col_suf}"].astype(bool)
            if f"diff_robust_{col_suf}" in df.columns
            else df[f"diff_{col_suf}"].astype(bool),
        })

    elif da_method == "MaAsLin2":
        df = pd.read_csv(out_dir / "maaslin2_results_with_original_ids.tsv", sep="\t")
        sub = df[(df["metadata"] == "group") & (df["value"] == target_contrast)].copy()
        out = pd.DataFrame({
            "feature_id": sub["feature_id"].astype(str),
            "effect_size": pd.to_numeric(sub["coef"], errors="coerce"),
            "effect_metric": "MaAsLin2_TSS_LOG_coef",
            "secondary_effect": pd.to_numeric(sub["stderr"], errors="coerce"),
            "p_value": pd.to_numeric(sub["pval"], errors="coerce"),
            "q_value": pd.to_numeric(sub["qval"], errors="coerce"),
        })
        out["significant"] = out["q_value"] < config.ALPHA
        out["significant_primary"] = out["significant"]

    elif da_method == "LinDA":
        fname = f"group{target_contrast}.csv"
        df = pd.read_csv(out_dir / fname)
        fid_col = "feature_id" if "feature_id" in df.columns else "ZOTU"
        out = pd.DataFrame({
            "feature_id": df[fid_col].astype(str),
            "effect_size": pd.to_numeric(df["log2FoldChange"], errors="coerce"),
            "effect_metric": "LinDA_CLR_log2FC",
            "secondary_effect": pd.to_numeric(df["stat"], errors="coerce"),
            "p_value": pd.to_numeric(df["pvalue"], errors="coerce"),
            "q_value": pd.to_numeric(df["padj"], errors="coerce"),
            "significant": df["reject"].astype(bool),
            "significant_primary": df["reject"].astype(bool),
        })

    elif da_method == "DESeq2":
        cmap = {"IBD": "IBD_vs_Control.csv", "Crohns": "Crohns_vs_Control.csv", "Ulcerative_colitis": "UC_vs_Control.csv"}
        df = pd.read_csv(out_dir / cmap[target_contrast])
        fid_col = "feature_id" if "feature_id" in df.columns else "ZOTU_ID"
        out = pd.DataFrame({
            "feature_id": df[fid_col].astype(str),
            "effect_size": pd.to_numeric(df["log2FoldChange"], errors="coerce"),
            "effect_metric": "DESeq2_poscounts_log2FC",
            "secondary_effect": pd.to_numeric(df["stat"], errors="coerce"),
            "p_value": pd.to_numeric(df["pvalue"], errors="coerce"),
            "q_value": pd.to_numeric(df["padj"], errors="coerce"),
        })
        out["significant"] = out["q_value"].fillna(1.0) < config.ALPHA
        out["significant_primary"] = out["significant"]
    else:
        raise ValueError(da_method)

    out["direction"] = _direction(out["effect_size"])
    out["signed_log10_p"] = _signed_log10p(out["effect_size"], out["p_value"])
    return out


def run_lefse_combo(seq_method: str, tax_db: str, counts_tsv: Path,
                    meta_csv: Path, lefse_tax_tsv: Path, out_dir: Path) -> pd.DataFrame:
    """Execute Yousef's fixed LEfSe.R on one (denoiser, taxonomy) combination."""
    rscript = config.tool("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found")
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        rscript,
        str(config.REPO_ROOT / "part_3" / "lefse" / "LEfSe.R"),
        "--sequence-method", seq_method.upper(),
        "--input-format", "FEATURES_BY_SAMPLES_CSV",
        "--counts", str(counts_tsv),
        "--metadata", str(meta_csv),
        "--taxonomy-classifier", tax_db.upper(),
        "--taxonomy", str(lefse_tax_tsv),
        "--prevalence", str(config.PREVALENCE),
        "--lda-threshold", "2.0",
        "--no-plots",
        "--out", str(out_dir),
    ]
    _exec_r(cmd, out_dir / "runner_wrapper.log")
    for rds in out_dir.glob("*.rds"):
        rds.unlink(missing_ok=True)
    (out_dir / "relative_abundance_CPM.csv").unlink(missing_ok=True)

    nat = pd.read_csv(out_dir / "lefse_native_results.csv")
    if nat.empty:
        return pd.DataFrame(columns=[
            "feature_id", "taxonomic_rank", "Genus", "effect_size", "effect_metric",
            "p_value", "q_value", "significant", "significant_primary", "direction", "signed_log10_p",
        ])
    ranks = nat["Rank"].astype(str).str.lower() if "Rank" in nat.columns else "clade"

    def _extract_genus(path_str: str, rnk: str) -> str:
        if rnk == "genus" and "g__" in path_str:
            return path_str.split("g__")[-1].split("|")[0]
        return "NA"

    genera = [_extract_genus(str(f), str(r)) for f, r in zip(nat["features"], ranks)]
    scores = pd.to_numeric(nat["scores"], errors="coerce")
    out = pd.DataFrame({
        "feature_id": nat["features"].astype(str),
        "taxonomic_rank": ranks,
        "Genus": genera,
        "Genus_propagated": genera,
        "effect_size": scores,
        "effect_metric": "LEfSe_LDA_score",
        "p_value": np.nan,
        "q_value": np.nan,
        "significant": scores.abs() >= 2.0,
        "significant_primary": scores.abs() >= 2.0,
        "direction": _direction(scores),
        "signed_log10_p": scores,  # LEfSe is rank-ordered by signed LDA score (Brief Sec 8.C)
    })
    return out


def annotate_with_taxonomy(std_da: pd.DataFrame, tax_tsv: Path, prefix_df: pd.DataFrame | None) -> pd.DataFrame:
    tax = pd.read_csv(tax_tsv, sep="\t").drop_duplicates("feature_id").set_index("feature_id")
    cols = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species",
            "Genus_propagated", "taxonomic_level", "taxon", "assigned_taxonomy"]
    keep_cols = [c for c in cols if c in tax.columns]
    merged = std_da.join(tax[keep_cols], on="feature_id")
    if prefix_df is not None:
        pmap = prefix_df.drop_duplicates("feature_id").set_index("feature_id")[["prefix_230bp", "seq_length"]]
        merged = merged.join(pmap, on="feature_id")
    return merged


def run(force: bool = False) -> list[StepResult]:
    config.ensure_dirs()
    results: list[StepResult] = []
    meta_bin = config.STD_DIR / "cohort_70_unified_metadata.csv"
    meta_sub = config.STD_DIR / "cohort_70_subtype_metadata.csv"
    prefixes_all = pd.read_csv(config.STD_DIR / "cohort_70_feature_sequences_230bp.csv")

    # ------------------------------------------------------------------
    # Phase 1: 20 Native Feature-Level Statistical Runs (4 Denoisers x 5 Count DA Tools)
    # ------------------------------------------------------------------
    native_root = config.DA_DIR / "native_feature"
    grid_root = config.DA_DIR / "grid_48"
    genus_root = config.DA_DIR / "genus_tier"
    sens_root = config.DA_DIR / "sensitivity"

    feature_jobs = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        cts = config.STD_DIR / f"{slug}_counts.tsv"
        for da in config.FEATURE_LEVEL_METHODS:
            dslug = DA_SLUG[da]
            odir = native_root / slug / dslug
            std_parsed = odir / "parsed_feature_da.csv"

            def _job_fn(da_m=da, seq_m=seq, c_p=cts, o_d=odir, sp=std_parsed):
                run_single_count_da(da_m, seq_m, c_p, meta_bin, o_d, analysis="unadjusted", is_genus=False)
                parsed = parse_native_count_da(da_m, o_d, "IBD")
                parsed.to_csv(sp, index=False)
                return {
                    "n_tested": int(len(parsed)),
                    "n_sig": int(parsed["significant"].sum()),
                }

            feature_jobs.append((
                f"da_feature_{slug}_{dslug}",
                config.CACHE_DIR / f"da_feature_{slug}_{dslug}",
                [cts, meta_bin],
                {"method": da, "seq": seq, "contrast": "IBD_vs_Control", "prev": config.PREVALENCE},
                [std_parsed],
                _job_fn,
            ))

    with ThreadPoolExecutor(max_workers=config.THREADS) as pool:
        futs = [pool.submit(run_cached, *jb, force=force) for jb in feature_jobs]
        for f in as_completed(futs):
            results.append(f.result())

    # Materialize all 40 feature-level (seq x tax x da) combinations in grid_48/
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        pref_sub = prefixes_all[prefixes_all["sequence_method"] == seq]
        for tax in config.TAXONOMIES:
            tax_tsv = config.TAX_DIR / f"{slug}_{tax.lower()}_taxonomy.tsv"
            for da in config.FEATURE_LEVEL_METHODS:
                dslug = DA_SLUG[da]
                src_csv = native_root / slug / dslug / "parsed_feature_da.csv"
                combo_id = f"{seq}__{tax}__{da}"
                cdir = grid_root / combo_id
                out_csv = cdir / "standardized_da_results.csv"

                def _ann_fn(sc=src_csv, tt=tax_tsv, ps=pref_sub, oc=out_csv, sm=seq, tx=tax, dm=da):
                    cdir_local = oc.parent
                    cdir_local.mkdir(parents=True, exist_ok=True)
                    base = pd.read_csv(sc)
                    ann = annotate_with_taxonomy(base, tt, ps)
                    ann.insert(0, "da_method", dm)
                    ann.insert(0, "taxonomy_database", tx)
                    ann.insert(0, "sequence_method", sm)
                    ann["comparison"] = "IBD_vs_Control"
                    ann["tier"] = "feature_native"
                    ann.to_csv(oc, index=False)
                    return {"n_tested": int(len(ann)), "n_sig": int(ann["significant"].sum())}

                results.append(run_cached(
                    f"grid48_{combo_id}",
                    config.CACHE_DIR / f"grid48_{combo_id}",
                    [src_csv, tax_tsv],
                    {"combo": combo_id},
                    [out_csv],
                    _ann_fn,
                    force=force,
                ))

    # ------------------------------------------------------------------
    # Phase 2: 8 LEfSe Clade-Hierarchy Runs (completing all 48 combinations!)
    # ------------------------------------------------------------------
    lefse_jobs = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        cts = config.STD_DIR / f"{slug}_counts.tsv"
        for tax in config.TAXONOMIES:
            ltax = config.TAX_DIR / "lefse_clades" / f"{slug}_{tax.lower()}_lefse_taxonomy.tsv"
            combo_id = f"{seq}__{tax}__LEfSe"
            cdir = grid_root / combo_id
            out_csv = cdir / "standardized_da_results.csv"

            def _lef_fn(sm=seq, tx=tax, cp=cts, lt=ltax, cd=cdir, oc=out_csv):
                df = run_lefse_combo(sm, tx, cp, meta_bin, lt, cd / "native")
                df.insert(0, "da_method", "LEfSe")
                df.insert(0, "taxonomy_database", tx)
                df.insert(0, "sequence_method", sm)
                df["comparison"] = "IBD_vs_Control"
                df["tier"] = "clade_hierarchy"
                df.to_csv(oc, index=False)
                # Also write the Genus-rank LEfSe slice into genus_tier/ for 48-way Genus comparison
                gdir = genus_root / f"{sm}__{tx}__LEfSe"
                gdir.mkdir(parents=True, exist_ok=True)
                gdf = df[df["taxonomic_rank"] == "genus"].copy()
                gdf["feature_id"] = gdf["Genus"]
                gdf.to_csv(gdir / "standardized_da_results.csv", index=False)
                return {
                    "n_sig_clades": int(len(df)),
                    "n_sig_genera": int(len(gdf)),
                }

            lefse_jobs.append((
                f"grid48_{combo_id}",
                config.CACHE_DIR / f"grid48_{combo_id}",
                [cts, meta_bin, ltax],
                {"combo": combo_id, "lda": 2.0, "kw": 0.05},
                [out_csv, genus_root / combo_id / "standardized_da_results.csv"],
                _lef_fn,
            ))

    with ThreadPoolExecutor(max_workers=config.THREADS) as pool:
        futs = [pool.submit(run_cached, *jb, force=force) for jb in lefse_jobs]
        for f in as_completed(futs):
            results.append(f.result())

    # ------------------------------------------------------------------
    # Phase 3: 40 Genus-Aggregated Count DA Runs (4 Denoisers x 2 Taxonomies x 5 DA Tools)
    # ------------------------------------------------------------------
    genus_jobs = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        for tax in config.TAXONOMIES:
            g_cts = config.TAX_DIR / "genus_counts" / f"{slug}_{tax.lower()}_genus_counts.tsv"
            for da in config.FEATURE_LEVEL_METHODS:
                combo_id = f"{seq}__{tax}__{da}"
                gdir = genus_root / combo_id
                out_csv = gdir / "standardized_da_results.csv"

                def _gjob(dm=da, sm=seq, tx=tax, gc=g_cts, gd=gdir, oc=out_csv):
                    run_single_count_da(dm, sm, gc, meta_bin, gd / "native", analysis="unadjusted", is_genus=True)
                    parsed = parse_native_count_da(dm, gd / "native", "IBD")
                    parsed["Genus"] = parsed["feature_id"]
                    parsed["Genus_propagated"] = parsed["feature_id"]
                    parsed.insert(0, "da_method", dm)
                    parsed.insert(0, "taxonomy_database", tx)
                    parsed.insert(0, "sequence_method", sm)
                    parsed["comparison"] = "IBD_vs_Control"
                    parsed["tier"] = "genus_aggregated"
                    parsed.to_csv(oc, index=False)
                    return {"n_tested": int(len(parsed)), "n_sig": int(parsed["significant"].sum())}

                genus_jobs.append((
                    f"genus_da_{combo_id}",
                    config.CACHE_DIR / f"genus_da_{combo_id}",
                    [g_cts, meta_bin],
                    {"combo": combo_id, "tier": "genus_aggregated"},
                    [out_csv],
                    _gjob,
                ))

    with ThreadPoolExecutor(max_workers=config.THREADS) as pool:
        futs = [pool.submit(run_cached, *jb, force=force) for jb in genus_jobs]
        for f in as_completed(futs):
            results.append(f.result())

    # ------------------------------------------------------------------
    # Phase 4: Covariate & Subtype Sensitivity Tier (Genus SILVA + Feature-level)
    # ------------------------------------------------------------------
    sens_methods = ["ANCOM-BC2", "MaAsLin2", "LinDA", "DESeq2"]
    sens_jobs = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        g_cts = config.TAX_DIR / "genus_counts" / f"{slug}_silva_genus_counts.tsv"
        for da in sens_methods:
            for spec_name, mfile, mode, contrast in [
                ("age_sex_adjusted", meta_bin, "adjusted", "IBD"),
                ("age_sex_center_adjusted", meta_bin, "adjusted_center", "IBD"),
                ("subtype_Crohns_vs_Control", meta_sub, "unadjusted", "Crohns"),
                ("subtype_UC_vs_Control", meta_sub, "unadjusted", "Ulcerative_colitis"),
            ]:
                s_id = f"{seq}__SILVA__{da}__{spec_name}"
                sdir = sens_root / s_id
                out_csv = sdir / "standardized_da_results.csv"

                def _sjob(dm=da, sm=seq, gc=g_cts, mf=mfile, md=mode, ct=contrast,
                          sd=sdir, oc=out_csv, sn=spec_name):
                    # Subtype Crohns & UC share one 3-group fit per (seq, da)
                    nat_dir = sd.parent / f"_shared_subtype_{sm}_{DA_SLUG[dm]}" if sn.startswith("subtype_") else (sd / "native")
                    if not (sn == "subtype_UC_vs_Control" and nat_dir.exists()):
                        run_single_count_da(dm, sm, gc, mf, nat_dir, analysis=md, is_genus=True)
                    parsed = parse_native_count_da(dm, nat_dir, ct)
                    parsed["Genus"] = parsed["feature_id"]
                    parsed.insert(0, "specification", sn)
                    parsed.insert(0, "da_method", dm)
                    parsed.insert(0, "taxonomy_database", "SILVA")
                    parsed.insert(0, "sequence_method", sm)
                    parsed["comparison"] = f"{ct}_vs_Control"
                    sd.mkdir(parents=True, exist_ok=True)
                    parsed.to_csv(oc, index=False)
                    return {"n_tested": int(len(parsed)), "n_sig": int(parsed["significant"].sum())}

                sens_jobs.append((
                    f"sens_{s_id}",
                    config.CACHE_DIR / f"sens_{s_id}",
                    [g_cts, mfile],
                    {"spec": s_id},
                    [out_csv],
                    _sjob,
                ))

    # Run sensitivity jobs with 2 workers so shared_subtype fits do not collide
    for jb in sens_jobs:
        results.append(run_cached(*jb, force=force))

    # Export consolidated 48-row DA summary table (both feature_native/clade & genus_aggregated)
    summary_48 = []
    for seq in config.DENOISERS:
        for tax in config.TAXONOMIES:
            for da in config.DA_METHODS:
                cid = f"{seq}__{tax}__{da}"
                fdf = pd.read_csv(grid_root / cid / "standardized_da_results.csv")
                gdf = pd.read_csv(genus_root / cid / "standardized_da_results.csv")
                summary_48.append({
                    "combination_id": cid,
                    "sequence_method": seq,
                    "taxonomy_database": tax,
                    "da_method": da,
                    "feature_tier_tested": int(len(fdf)),
                    "feature_tier_significant": int(fdf["significant"].sum()),
                    "feature_tier_ibd_enriched": int(((fdf["significant"]) & (fdf["direction"] == "IBD")).sum()),
                    "feature_tier_control_enriched": int(((fdf["significant"]) & (fdf["direction"] == "Control")).sum()),
                    "genus_tier_tested": int(len(gdf)),
                    "genus_tier_significant": int(gdf["significant"].sum()),
                    "genus_tier_ibd_enriched": int(((gdf["significant"]) & (gdf["direction"] == "IBD")).sum()),
                    "genus_tier_control_enriched": int(((gdf["significant"]) & (gdf["direction"] == "Control")).sum()),
                })
    pd.DataFrame(summary_48).to_csv(config.DA_DIR / "da_48_combinations_summary.csv", index=False)

    return results


if __name__ == "__main__":
    rs = run(force="--force" in sys.argv)
    failed = [r for r in rs if r.status == "FAILED"]
    print(f"Completed {len(rs)} DA tasks | FAILED: {len(failed)}")
    for r in failed:
        print("FAILED:", r.step, r.message)
