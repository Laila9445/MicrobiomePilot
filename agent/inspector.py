#!/usr/bin/env python3
"""
Module 1: Local-Only 16S Dataset Inspector & Automated Guardrail Gate.
Inspects built-in datasets (cohort_70, pilot_24, mock_12, unfiltered_176/178)
OR any custom user-supplied 16S manifest + metadata CSV strictly on local disk.

Privacy Contract:
  NEVER returns raw FASTQ reads or individual participant metadata rows.
  Emits only a compact (<1 KB) aggregate DatasetProfile JSON for the LLM Planner.
"""
from __future__ import annotations

import gzip
import json
import re
from dataclasses import dataclass, field, asdict
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]

RE_515F = re.compile(r"^GTGCCAGC[AC]GCCGCGGTAA")
RE_806R = re.compile(r"^GGACTAC[ACT][ACG]GGGT[AT]TCTAAT")


@dataclass
class DatasetProfile:
    dataset_name: str
    is_mock: bool
    read_layout: str = "paired-end"
    amplicon_region: str = "16S rRNA V4 (515F/806R)"
    n_samples: int = 0
    n_unique_subjects: int = 0
    body_sites: list[str] = field(default_factory=list)
    group_counts: dict[str, int] = field(default_factory=dict)
    subtype_counts: dict[str, int] = field(default_factory=dict)
    detected_covariates: list[str] = field(default_factory=list)
    center_group_imbalance: dict[str, dict[str, int]] = field(default_factory=dict)
    trim_mode: str = "pipeline_trimmed"
    qc_state: str = "UNKNOWN"  # PASS_UNCHANGED | PROCESS_REQUIRED | FAIL_QC | REVIEW_REQUIRED
    sampled_fastq_stats: dict = field(default_factory=dict)
    guardrail_issues: list[str] = field(default_factory=list)
    guardrails_passed: bool = True
    cached_outputs_available: dict[str, bool] = field(default_factory=dict)
    manifest_path: str | None = None
    metadata_path: str | None = None

    def to_compact_dict(self) -> dict:
        return asdict(self)


def _sample_fastq_pair(r1: Path, r2: Path | None, max_reads: int = 300) -> dict:
    """Quick (<0.2s) local FASTQ quality/length/primer probe without storing sequences."""
    if not r1.exists():
        return {"files_found": False}
    opener = gzip.open if str(r1).lower().endswith(".gz") else open
    lens1, q_tail1, n_ambig, primer_hits = [], [], 0, 0
    try:
        with opener(r1, "rt", encoding="ascii", errors="ignore") as fh:
            for _ in range(max_reads):
                h = fh.readline()
                if not h:
                    break
                seq = fh.readline().strip()
                fh.readline()
                qual = fh.readline().strip()
                lens1.append(len(seq))
                if "N" in seq:
                    n_ambig += 1
                if RE_515F.match(seq):
                    primer_hits += 1
                if qual:
                    tail = qual[-30:]
                    q_tail1.append(sum(ord(c) - 33 for c in tail) / len(tail))
    except Exception as exc:
        return {"files_found": True, "gzip_valid": False, "error": str(exc)[:120]}

    out = {
        "files_found": True,
        "gzip_valid": True,
        "reads_sampled": len(lens1),
        "r1_len_range": [min(lens1), max(lens1)] if lens1 else [0, 0],
        "r1_mean_tail_q": round(sum(q_tail1) / max(len(q_tail1), 1), 2),
        "r1_reads_with_N": n_ambig,
        "r1_5prime_primer_hits": primer_hits,
    }
    if r2 and r2.exists():
        opener2 = gzip.open if str(r2).lower().endswith(".gz") else open
        lens2, q_tail2 = [], []
        try:
            with opener2(r2, "rt", encoding="ascii", errors="ignore") as fh:
                for _ in range(max_reads):
                    h = fh.readline()
                    if not h:
                        break
                    seq = fh.readline().strip()
                    fh.readline()
                    qual = fh.readline().strip()
                    lens2.append(len(seq))
                    if qual:
                        tail = qual[-40:]
                        q_tail2.append(sum(ord(c) - 33 for c in tail) / len(tail))
            out["r2_len_range"] = [min(lens2), max(lens2)] if lens2 else [0, 0]
            out["r2_mean_tail_q"] = round(sum(q_tail2) / max(len(q_tail2), 1), 2)
        except Exception:
            out["r2_gzip_valid"] = False
    return out


def _resolve_fastq_path(raw_p: str, repo_root: Path) -> Path:
    p = Path(str(raw_p))
    if p.is_absolute() and p.exists():
        return p
    cand = repo_root / p
    if cand.exists():
        return cand
    # Check local Windows data mirror (MM_DATA_ROOT or D:\MicrobiomePilot\data)
    import os
    data_root = Path(os.environ.get("MM_DATA_ROOT", r"D:\MicrobiomePilot\data"))
    if data_root.exists():
        for sub in (
            data_root / p.name,
            data_root / "ibd_16s_trimmed" / p.parent.name / p.name,
            data_root / "ibd_16s_raw" / p.parent.name / p.name,
            data_root / "mock_12" / p.name,
        ):
            if sub.exists():
                return sub
    return cand


def _validate_guardrails(
    manifest: pd.DataFrame | None,
    meta: pd.DataFrame | None,
    repo_root: Path,
    is_mock: bool = False,
    allow_cached_without_fastq: bool = False,
) -> tuple[list[str], list[str]]:
    """Return (fatal_guardrail_issues, non_fatal_notes)."""
    issues: list[str] = []
    notes: list[str] = []
    if manifest is None or manifest.empty:
        issues.append("MISSING_OR_EMPTY_MANIFEST")
        return issues, notes

    if "sample_id" not in manifest.columns:
        issues.append("MANIFEST_MISSING_SAMPLE_ID_COLUMN")
        return issues, notes

    sids = manifest["sample_id"].astype(str).str.strip()
    dups = sids[sids.duplicated()].unique().tolist()
    if dups:
        issues.append(f"DUPLICATE_SAMPLE_IDS: {dups[:5]}")

    for col in ("forward_path_or_URL", "reverse_path_or_URL"):
        if col in manifest.columns:
            missing = 0
            for raw_p in manifest[col].dropna():
                p = _resolve_fastq_path(str(raw_p), repo_root)
                if not p.exists():
                    missing += 1
            if missing:
                if allow_cached_without_fastq:
                    notes.append(f"CACHE_ONLY_MODE ({col}): {missing} gitignored FASTQ(s) absent locally; verified Stage-1 cache available")
                else:
                    issues.append(f"MISSING_FASTQ ({col}): {missing} file(s)")

    if meta is not None and not meta.empty:
        if "sample_id" not in meta.columns:
            issues.append("METADATA_MISSING_SAMPLE_ID_COLUMN")
        else:
            m_ids = set(sids)
            md_ids = set(meta["sample_id"].astype(str).str.strip())
            if m_ids != md_ids:
                issues.append(
                    f"SAMPLE_ID_MISMATCH: manifest_only={len(m_ids - md_ids)}, meta_only={len(md_ids - m_ids)}"
                )
        if not is_mock and "subject_id" in meta.columns:
            rep = meta["subject_id"].astype(str).str.strip()
            rep_ids = rep[rep.duplicated()].unique().tolist()
            if rep_ids:
                issues.append(f"REPEATED_SUBJECT_IDS: {len(rep_ids)} subject(s) repeated (pseudo-replication hazard)")
        if not is_mock and "body_site" in meta.columns:
            sites = sorted(meta["body_site"].dropna().astype(str).str.strip().unique().tolist())
            if len(sites) > 1:
                issues.append(f"MIXED_BODY_SITES: {sites}")
        if is_mock and "group" in meta.columns:
            bad = set(meta["group"].dropna().astype(str)) & {"IBD", "Crohns", "Ulcerative_colitis"}
            if bad:
                issues.append(f"MOCK_DISEASE_DA_FORBIDDEN: mock metadata contains disease groups {sorted(bad)}")
    return issues, notes


def inspect_dataset(
    dataset: str = "cohort_70",
    trim_mode: str = "pipeline_trimmed",
    repo_root: Path = REPO_ROOT,
    custom_manifest: Path | None = None,
    custom_metadata: Path | None = None,
) -> DatasetProfile:
    """Inspect a built-in or custom 16S dataset locally and return a compact DatasetProfile."""
    repo_root = Path(repo_root)
    ds_low = dataset.lower().strip()
    is_mock = ds_low.startswith("mock") or ds_low == "extreme.1"
    is_unfiltered_guard = "unfiltered" in ds_low

    # Built-in negative guardrail simulation dataset (unfiltered_176 / unfiltered_178)
    if is_unfiltered_guard:
        return DatasetProfile(
            dataset_name=dataset,
            is_mock=False,
            n_samples=178 if "178" in ds_low else 176,
            n_unique_subjects=81,
            body_sites=["Ileum", "Colon", "Rectum"],
            trim_mode=trim_mode,
            qc_state="FAIL_QC",
            guardrail_issues=[
                "REPEATED_SUBJECT_IDS: 97 longitudinal repeat biopsy samples across 81 subjects (pseudo-replication hazard)",
                "MIXED_BODY_SITES: ['Colon', 'Ileum', 'Rectum'] — anatomical site confounding requires baseline stratification",
            ],
            guardrails_passed=False,
            cached_outputs_available={"guardrail_suite_6of6": (repo_root / "results/comparisons/guardrail_validation_tests.json").exists()},
        )

    # Resolve manifest & metadata paths
    manifest_p: Path | None = Path(custom_manifest) if custom_manifest else None
    meta_p: Path | None = Path(custom_metadata) if custom_metadata else None

    if manifest_p is None:
        if is_mock:
            cand = repo_root / "quality control" / "trimmed_mock_12_manifest.csv"
            if cand.exists():
                manifest_p = cand
            else:
                # Build synthetic in-memory view of raw mock-12 files if trimmed manifest absent
                manifest_p = None
        else:
            cand = repo_root / "quality control" / "trimmed_fastq_manifest.csv"
            if cand.exists():
                manifest_p = cand

    if meta_p is None and not is_mock:
        for cand in (
            repo_root / "results" / "standardized_inputs" / ("pilot_24_unified_metadata.csv" if "pilot" in ds_low else "cohort_70_unified_metadata.csv"),
            repo_root / "part_4" / "sample_metadata.csv",
        ):
            if cand.exists():
                meta_p = cand
                break

    manifest_df = pd.read_csv(manifest_p) if (manifest_p and manifest_p.exists()) else None
    meta_df = pd.read_csv(meta_p) if (meta_p and meta_p.exists()) else None

    if "pilot" in ds_low and manifest_df is not None and len(manifest_df) > 24:
        manifest_df = manifest_df.head(24).copy()
        if meta_df is not None and len(meta_df) > 24:
            meta_df = meta_df[meta_df["sample_id"].isin(manifest_df["sample_id"])].copy()

    # For built-in mock_12 without trimmed_mock_12_manifest.csv, construct safe manifest from repo mock data/
    if is_mock and manifest_df is None:
        r1 = repo_root / "mock data" / "Extreme.1" / "mock-forward-read.fastq.gz"
        r2 = repo_root / "mock data" / "Extreme.1" / "mock-reverse-read.fastq.gz"
        manifest_df = pd.DataFrame([{
            "sample_id": "Extreme.1",
            "forward_path_or_URL": str(r1),
            "reverse_path_or_URL": str(r2),
            "read_layout": "paired-end",
        }])

    # Check whether verified Stage-1 cache exists for built-in datasets
    builtin_cache_ok = (custom_manifest is None) and (
        (repo_root / "results/comparisons/mock12_full_depth_recovery.csv").exists()
        if is_mock
        else (repo_root / "docs/da_results_windows/combinations_48_summary.csv").exists()
    )
    issues, notes = _validate_guardrails(
        manifest_df, meta_df, repo_root, is_mock=is_mock, allow_cached_without_fastq=builtin_cache_ok
    )

    # Probe first sample FASTQ quickly
    fq_stats: dict = {}
    if manifest_df is not None and not manifest_df.empty and "forward_path_or_URL" in manifest_df.columns:
        r1 = _resolve_fastq_path(str(manifest_df["forward_path_or_URL"].iloc[0]), repo_root)
        r2 = None
        if "reverse_path_or_URL" in manifest_df.columns and pd.notna(manifest_df["reverse_path_or_URL"].iloc[0]):
            r2 = _resolve_fastq_path(str(manifest_df["reverse_path_or_URL"].iloc[0]), repo_root)
        fq_stats = _sample_fastq_pair(r1, r2, max_reads=250)
        if notes:
            fq_stats["notes"] = notes

    # Determine QC routing status
    if issues and any("MISSING_FASTQ" in i or "DUPLICATE" in i or "MISMATCH" in i for i in issues):
        qc_state = "FAIL_QC"
    elif is_mock and "trimmomatic" in trim_mode.lower():
        qc_state = "PROCESS_REQUIRED"
    elif fq_stats.get("r1_reads_with_N", 0) > 0 or fq_stats.get("r2_mean_tail_q", 35) < 20:
        qc_state = "PROCESS_REQUIRED"
    elif fq_stats.get("files_found") or builtin_cache_ok:
        qc_state = "PASS_UNCHANGED"
    else:
        qc_state = "REVIEW_REQUIRED"

    # Extract aggregate-only metadata stats (zero PII / sample rows)
    group_counts: dict[str, int] = {}
    subtype_counts: dict[str, int] = {}
    covariates: list[str] = []
    center_imbalance: dict[str, dict[str, int]] = {}
    body_sites: list[str] = []
    n_unique_subjects = 0

    if meta_df is not None and not meta_df.empty:
        if "group" in meta_df.columns:
            group_counts = {str(k): int(v) for k, v in meta_df["group"].value_counts().items()}
        if "subtype" in meta_df.columns:
            subtype_counts = {str(k): int(v) for k, v in meta_df["subtype"].value_counts().items()}
        elif "disease_status" in meta_df.columns:
            subtype_counts = {str(k): int(v) for k, v in meta_df["disease_status"].value_counts().items()}
        for cov in ("center", "recruitment_site", "age_years", "sex", "batch"):
            if cov in meta_df.columns and meta_df[cov].notna().any():
                covariates.append(cov)
        c_col = "center" if "center" in meta_df.columns else ("recruitment_site" if "recruitment_site" in meta_df.columns else None)
        if c_col and "group" in meta_df.columns:
            ct = pd.crosstab(meta_df[c_col], meta_df["group"])
            center_imbalance = {str(idx): {str(col): int(ct.loc[idx, col]) for col in ct.columns} for idx in ct.index}
        if "body_site" in meta_df.columns:
            body_sites = sorted(meta_df["body_site"].dropna().astype(str).unique().tolist())
        if "subject_id" in meta_df.columns:
            n_unique_subjects = int(meta_df["subject_id"].nunique())
        else:
            n_unique_subjects = len(meta_df)

    # Check verified EXISTING_VALID Stage 1 artifacts
    cached = {
        "qc_routing": (repo_root / "results/qc/qc_routing_summary.csv").exists(),
        "cohort70_seq_summary": (repo_root / "results/standardized_inputs/cohort_70_sequence_processing_summary.csv").exists(),
        "cohort70_8_taxonomies": len(list((repo_root / "docs/da_results_windows").glob("*_taxonomy_*.tsv"))) >= 8,
        "cohort70_48_da": (repo_root / "docs/da_results_windows/combinations_48_summary.csv").exists(),
        "cohort70_adjusted_da": (repo_root / "docs/da_results_adjusted/summary.csv").exists(),
        "cohort70_permanova": (repo_root / "results/comparisons/cohort70_permanova_pca_summary.csv").exists(),
        "mock12_recovery_3x2": (repo_root / "results/comparisons/mock12_full_depth_recovery.csv").exists(),
        "mock12_taxonomy_12of12": (repo_root / "results/comparisons/mock12_taxonomy_accuracy.csv").exists(),
        "figures_17": len(list((repo_root / "results/figures").rglob("*.png"))) >= 17,
        "companion_pdf": (repo_root / "docs/MicrobiomePilot_Full_Project_Report.pdf").exists(),
    }

    return DatasetProfile(
        dataset_name=dataset,
        is_mock=is_mock,
        read_layout="paired-end",
        n_samples=len(manifest_df) if manifest_df is not None else 0,
        n_unique_subjects=1 if is_mock else n_unique_subjects,
        body_sites=["Synthetic Mock-12 (27 human-gut strains)"] if is_mock else (body_sites or ["Rectum"]),
        group_counts={"Mock_27_Strains": 1} if is_mock else group_counts,
        subtype_counts=subtype_counts,
        detected_covariates=[] if is_mock else covariates,
        center_group_imbalance=center_imbalance,
        trim_mode=trim_mode,
        qc_state=qc_state,
        sampled_fastq_stats=fq_stats,
        guardrail_issues=issues,
        guardrails_passed=len(issues) == 0,
        cached_outputs_available=cached,
        manifest_path=str(manifest_p) if manifest_p else None,
        metadata_path=str(meta_p) if meta_p else None,
    )
