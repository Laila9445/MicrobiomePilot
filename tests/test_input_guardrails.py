#!/usr/bin/env python3
"""
Negative / guardrail validation tests (Project Brief v2, Section 3.D).
Verifies our input-validation checks catch:
  1. Duplicate sample IDs
  2. Repeated subject IDs (unfiltered cohort hazard like unfiltered_176/178)
  3. Missing FASTQ paths
  4. Metadata vs manifest sample mismatch
  5. Mock-12 disease-DA prohibition rule
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path
import pandas as pd


def validate_manifest_and_metadata(manifest: pd.DataFrame, meta: pd.DataFrame, is_mock: bool = False) -> list[str]:
    issues = []
    # 1. Duplicate sample IDs
    dups = manifest["sample_id"][manifest["sample_id"].duplicated()].tolist()
    if dups:
        issues.append(f"DUPLICATE_SAMPLE_IDS: {dups}")
    # 2. Repeated subjects (biological cohorts should enforce 1 sample/subject by default)
    if not is_mock and "subject_id" in meta.columns:
        rep = meta["subject_id"][meta["subject_id"].duplicated()].unique().tolist()
        if rep:
            issues.append(f"REPEATED_SUBJECT_IDS: {rep}")
    # 3. Missing FASTQ paths
    for col in ("forward_path_or_URL", "reverse_path_or_URL"):
        if col in manifest.columns:
            missing = [str(p) for p in manifest[col] if not Path(str(p)).exists()]
            if missing:
                issues.append(f"MISSING_FASTQ ({col}): {len(missing)} file(s)")
    # 4. Metadata <-> manifest mismatch
    m_ids = set(manifest["sample_id"].astype(str))
    md_ids = set(meta["sample_id"].astype(str))
    if m_ids != md_ids:
        issues.append(f"SAMPLE_ID_MISMATCH: manifest_only={sorted(m_ids-md_ids)}, meta_only={sorted(md_ids-m_ids)}")
    # 5. Mock dataset must not carry disease-group DA contrast
    if is_mock and "group" in meta.columns and set(meta["group"].dropna().unique()) & {"IBD", "Crohns", "Ulcerative_colitis"}:
        issues.append("MOCK_DISEASE_DA_FORBIDDEN")
    return issues


def run_tests() -> dict:
    results = {}
    with tempfile.TemporaryDirectory() as td:
        f1 = Path(td) / "s1_R1.fastq.gz"
        f2 = Path(td) / "s1_R2.fastq.gz"
        f1.write_text("@r1\nACGT\n+\nIIII\n")
        f2.write_text("@r1\nACGT\n+\nIIII\n")

        # Valid case
        ok_man = pd.DataFrame([{"sample_id": "S1", "forward_path_or_URL": str(f1), "reverse_path_or_URL": str(f2)}])
        ok_meta = pd.DataFrame([{"sample_id": "S1", "subject_id": "U1", "group": "Control"}])
        assert validate_manifest_and_metadata(ok_man, ok_meta) == []
        results["valid_baseline"] = "PASS"

        # Negative test 1: duplicate sample_id
        dup_man = pd.concat([ok_man, ok_man], ignore_index=True)
        iss = validate_manifest_and_metadata(dup_man, ok_meta)
        assert any("DUPLICATE_SAMPLE_IDS" in i for i in iss)
        results["catch_duplicate_sample_ids"] = "PASS"

        # Negative test 2: repeated subject_id (simulating unfiltered_176 / unfiltered_178)
        rep_man = pd.DataFrame([
            {"sample_id": "S1", "forward_path_or_URL": str(f1), "reverse_path_or_URL": str(f2)},
            {"sample_id": "S2", "forward_path_or_URL": str(f1), "reverse_path_or_URL": str(f2)},
        ])
        rep_meta = pd.DataFrame([
            {"sample_id": "S1", "subject_id": "U1", "group": "IBD"},
            {"sample_id": "S2", "subject_id": "U1", "group": "IBD"},
        ])
        iss = validate_manifest_and_metadata(rep_man, rep_meta)
        assert any("REPEATED_SUBJECT_IDS" in i for i in iss)
        results["catch_repeated_subject_ids"] = "PASS"

        # Negative test 3: missing FASTQ file
        miss_man = pd.DataFrame([{"sample_id": "S1", "forward_path_or_URL": str(Path(td) / "nope.fq.gz"), "reverse_path_or_URL": str(f2)}])
        iss = validate_manifest_and_metadata(miss_man, ok_meta)
        assert any("MISSING_FASTQ" in i for i in iss)
        results["catch_missing_fastq"] = "PASS"

        # Negative test 4: metadata <-> manifest mismatch
        bad_meta = pd.DataFrame([{"sample_id": "S999", "subject_id": "U9", "group": "Control"}])
        iss = validate_manifest_and_metadata(ok_man, bad_meta)
        assert any("SAMPLE_ID_MISMATCH" in i for i in iss)
        results["catch_metadata_mismatch"] = "PASS"

        # Negative test 5: mock dataset disease DA guard
        mock_meta = pd.DataFrame([{"sample_id": "S1", "subject_id": "MOCK", "group": "IBD"}])
        iss = validate_manifest_and_metadata(ok_man, mock_meta, is_mock=True)
        assert any("MOCK_DISEASE_DA_FORBIDDEN" in i for i in iss)
        results["catch_mock_disease_da"] = "PASS"

    return results


if __name__ == "__main__":
    res = run_tests()
    out = Path(__file__).resolve().parents[1] / "results" / "comparisons" / "guardrail_validation_tests.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
    print(f"ALL {len(res)}/{len(res)} GUARDRAIL TESTS PASSED -> {out}")
