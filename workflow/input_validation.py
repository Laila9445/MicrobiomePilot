"""Stage 0 & Step 1 Input Validation, Format-Trap Normalization & Guardrails.

Resolves all 4 upstream format traps identified in the project audit while
enforcing the Project Brief's Golden Rule (strict 1-to-1 ``sample_id`` match)
and negative-control study-design guardrails (repeated subjects, mixed body
sites, missing SRA runs, low sequencing depth):

* **Trap #1 (Metadata labels)**: Harmonizes Drive ``sample_metadata.csv``
  (``group = IBD / control``, ``disease_status = CD / UC / nonIBD``,
  ``recruitment_site``, ``included_in_pilot``) with GitHub
  ``part_4/sample_metadata.csv`` (``group = Crohns / Ulcerative_colitis /
  Control``) into ``results/standardized_inputs/cohort_70_unified_metadata.csv``
  plus analysis-ready views for binary Pooled ``IBD`` vs ``Control`` and
  3-group ``Control`` / ``Crohns`` / ``Ulcerative_colitis`` sensitivity runs.
* **Guardrails**: Provides ``validate_study_design()`` validating single
  baseline visit per ``subject_id``, single ``body_site`` (``Rectum``),
  minimum read depth, and 1-to-1 manifest pairing.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from . import config
from .cache_manager import StepResult, run_cached

SUBTYPE_MAP = {
    "CD": "Crohns",
    "Crohns": "Crohns",
    "UC": "Ulcerative_colitis",
    "Ulcerative_colitis": "Ulcerative_colitis",
    "nonIBD": "Control",
    "Control": "Control",
    "control": "Control",
}

BINARY_MAP = {
    "Crohns": "IBD",
    "Ulcerative_colitis": "IBD",
    "IBD": "IBD",
    "CD": "IBD",
    "UC": "IBD",
    "Control": "Control",
    "control": "Control",
    "nonIBD": "Control",
}

CENTER_PREFIX = {
    "C": "Cedars-Sinai",
    "H": "Cincinnati",
    "M": "MGH",
    "P": "MGH Pediatrics",
}


def validate_study_design(meta: pd.DataFrame, manifest: pd.DataFrame | None = None,
                          min_read_pairs: int = 1000) -> dict:
    """Run Stage 0 study-design guardrails (Checks B02-B05, D06, D08)."""
    flags: list[str] = []
    checks: dict[str, bool] = {}

    sids = meta["sample_id"].astype(str).str.strip()
    checks["unique_sample_id"] = not sids.duplicated().any() and not (sids == "").any()
    if not checks["unique_sample_id"]:
        flags.append("DUPLICATE_OR_EMPTY_SAMPLE_ID")

    if "subject_id" in meta.columns:
        subjs = meta["subject_id"].astype(str).str.strip()
        dup_subj = int(subjs.duplicated().sum())
        checks["one_sample_per_subject"] = dup_subj == 0
        if dup_subj:
            flags.append(f"REPEATED_SUBJECTS:{dup_subj}")

    if "body_site" in meta.columns:
        sites = sorted(meta["body_site"].dropna().astype(str).str.strip().unique().tolist())
        checks["uniform_body_site"] = len(sites) == 1
        if len(sites) != 1:
            flags.append(f"MIXED_BODY_SITES:{sites}")

    if "read_pairs" in meta.columns:
        low = int((pd.to_numeric(meta["read_pairs"], errors="coerce").fillna(0) < min_read_pairs).sum())
        checks["adequate_read_depth"] = low == 0
        if low:
            flags.append(f"LOW_DEPTH_SAMPLES:{low}")

    if manifest is not None:
        msids = manifest["sample_id"].astype(str).str.strip()
        missing_in_man = sorted(set(sids) - set(msids))
        extra_in_man = sorted(set(msids) - set(sids))
        checks["manifest_1to1_match"] = not missing_in_man and not extra_in_man
        if missing_in_man:
            flags.append(f"MISSING_IN_MANIFEST:{missing_in_man[:5]}")
        if extra_in_man:
            flags.append(f"EXTRA_IN_MANIFEST:{extra_in_man[:5]}")

    return {
        "n_samples": int(len(meta)),
        "passed_all": len(flags) == 0,
        "checks": checks,
        "qc_design_flags": flags,
    }


def build_unified_metadata() -> dict:
    """Merge Drive and GitHub metadata tables and write harmonized CSVs."""
    drive_meta = pd.read_csv(config.DRIVE_METADATA)
    gh_meta = pd.read_csv(config.GITHUB_METADATA)
    trim_man = pd.read_csv(config.TRIMMED_MANIFEST)

    drive_meta["sample_id"] = drive_meta["sample_id"].astype(str).str.strip()
    gh_meta["sample_id"] = gh_meta["sample_id"].astype(str).str.strip()
    trim_man["sample_id"] = trim_man["sample_id"].astype(str).str.strip()

    if set(drive_meta["sample_id"]) != set(gh_meta["sample_id"]):
        diff = set(drive_meta["sample_id"]) ^ set(gh_meta["sample_id"])
        raise ValueError(f"Drive vs GitHub sample_id mismatch: {diff}")
    if set(drive_meta["sample_id"]) != set(trim_man["sample_id"]):
        diff = set(drive_meta["sample_id"]) ^ set(trim_man["sample_id"])
        raise ValueError(f"Metadata vs trimmed manifest sample_id mismatch: {diff}")

    gh_indexed = gh_meta.set_index("sample_id")
    man_indexed = trim_man.set_index("sample_id")

    rows = []
    label_discrepancies = 0
    # Note: Drive sample_metadata.csv set included_in_pilot='Yes' on all 70 rows after cohort expansion;
    # per PIPELINE_GUIDE.md Sec 2.A, rows 1..24 are the balanced Pilot-24 subset (8 CD + 8 UC + 8 Control)
    # and rows 25..70 are the Discovery +46 samples.
    all_marked_yes = (drive_meta["included_in_pilot"].astype(str).str.strip() == "Yes").all()
    for idx_i, r in enumerate(drive_meta.itertuples(index=False)):
        sid = r.sample_id
        gh_row = gh_indexed.loc[sid]
        man_row = man_indexed.loc[sid]

        drive_group_raw = str(r.group).strip()
        drive_ds_raw = str(r.disease_status).strip()
        gh_group_raw = str(gh_row["group"]).strip()

        if drive_group_raw != gh_group_raw:
            label_discrepancies += 1

        subtype = SUBTYPE_MAP[drive_ds_raw]
        gh_subtype = SUBTYPE_MAP[gh_group_raw]
        if subtype != gh_subtype:
            raise ValueError(f"Biological diagnosis conflict for {sid}: Drive={drive_ds_raw}, GitHub={gh_group_raw}")

        binary_group = BINARY_MAP[subtype]
        center = str(getattr(r, "recruitment_site", "") or CENTER_PREFIX[sid[0]]).strip()
        in_pilot = ("Yes" if idx_i < 24 else "No") if all_marked_yes else str(
            getattr(r, "included_in_pilot", man_row.get("included_in_pilot", "No"))
        ).strip()
        age = pd.to_numeric(r.age_years, errors="coerce")
        sex = str(r.sex).strip()

        rows.append({
            "sample_id": sid,
            "subject_id": str(r.subject_id).strip(),
            "group": binary_group,                # Primary Brief contrast: Control (20) vs IBD (50)
            "subtype": subtype,                   # Secondary contrast: Control (20) / Crohns (32) / Ulcerative_colitis (18)
            "disease_code": drive_ds_raw,         # CD / UC / nonIBD
            "age_years": None if pd.isna(age) else float(age),
            "sex": sex,
            "center": center,
            "included_in_pilot": in_pilot,
            "sample_type": str(r.sample_type).strip(),
            "body_site": str(r.body_site).strip(),
            "collection_timepoint": "Visit 1 (baseline)",
            "sra_run": str(r.sra_run).strip(),
            "ibdmdb_external_id": str(r.ibdmdb_external_id).strip(),
            "biosample": str(r.biosample).strip(),
            "raw_read_pairs": int(r.read_pairs),
            "drive_group_raw": drive_group_raw,
            "github_group_raw": gh_group_raw,
        })

    unified = pd.DataFrame(rows)
    assert len(unified) == 70, f"Expected 70 samples, got {len(unified)}"
    assert int((unified["group"] == "IBD").sum()) == 50
    assert int((unified["group"] == "Control").sum()) == 20
    assert int((unified["subtype"] == "Crohns").sum()) == 32
    assert int((unified["subtype"] == "Ulcerative_colitis").sum()) == 18
    assert int((unified["included_in_pilot"] == "Yes").sum()) == 24

    out_unified = config.STD_DIR / "cohort_70_unified_metadata.csv"
    unified.to_csv(out_unified, index=False)

    # Secondary 3-group metadata table where `group` holds subtype for subtype sensitivity runs
    sub_df = unified.copy()
    sub_df["binary_group"] = sub_df["group"]
    sub_df["group"] = sub_df["subtype"]
    out_subtype = config.STD_DIR / "cohort_70_subtype_metadata.csv"
    sub_df.to_csv(out_subtype, index=False)

    # Pilot-24 subset audit
    pilot_df = unified[unified["included_in_pilot"] == "Yes"].reset_index(drop=True)
    pilot_df.to_csv(config.STD_DIR / "pilot_24_unified_metadata.csv", index=False)

    guardrail_report = {
        "cohort_70": validate_study_design(drive_meta, trim_man),
        "pilot_24_counts": pilot_df["subtype"].value_counts().to_dict(),
        "cohort_70_binary_counts": unified["group"].value_counts().to_dict(),
        "cohort_70_subtype_counts": unified["subtype"].value_counts().to_dict(),
        "cohort_70_center_by_subtype": pd.crosstab(unified["center"], unified["subtype"]).to_dict(),
        "missing_age_samples": unified.loc[unified["age_years"].isna(), "sample_id"].tolist(),
        "drive_vs_github_raw_group_mismatches_resolved": label_discrepancies,
    }
    (config.STD_DIR / "input_validation_report.json").write_text(
        json.dumps(guardrail_report, indent=2)
    )
    return guardrail_report


def run(force: bool = False) -> StepResult:
    config.ensure_dirs()
    return run_cached(
        "input_validation",
        config.CACHE_DIR / "input_validation",
        [config.DRIVE_METADATA, config.GITHUB_METADATA, config.TRIMMED_MANIFEST],
        {"schema_version": 1},
        [
            config.STD_DIR / "cohort_70_unified_metadata.csv",
            config.STD_DIR / "cohort_70_subtype_metadata.csv",
            config.STD_DIR / "pilot_24_unified_metadata.csv",
            config.STD_DIR / "input_validation_report.json",
        ],
        build_unified_metadata,
        force=force,
    )


if __name__ == "__main__":
    r = run(force=True)
    print(r.step, r.status, r.message)
