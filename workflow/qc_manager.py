"""Brief Section 4 QC Decision Routing & Mock-12 Trimmomatic/FastQC Audit.

Wraps Laila's ``scripts/qc_stage1_validate.py`` checks and
``scripts/qc_trim_all70_and_mock.py`` trimming engine, audits the uploaded
``Mock12/`` FastQC, MultiQC and Trimmomatic outputs from Google Drive, and
assigns one automated ``qc_status`` per sample/stage:

* ``PASS_UNCHANGED``   - already-trimmed reads passing uniform length, 0-N,
                         pair-sync, and retention checks -> route directly
* ``PROCESS_REQUIRED`` - valid raw (or variable-length sliding-window) reads
                         requiring uniform 230/180 bp truncation + maxEE=(2,2)
* ``FAIL_QC``          - missing, corrupt, or unsynchronized files -> exclude
* ``REVIEW_REQUIRED``  - technically valid FASTQ with anomalous depth/retention
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import re
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

from . import config
from .cache_manager import run_cached

TRUNC_F, TRUNC_R, MAX_EE = 230, 180, 2.0
MIN_DEPTH = 1000
MIN_RETENTION = 50.0
TAIL_Q_THRESHOLD = 30.0


def _load_trim_module():
    path = config.REPO_ROOT / "scripts" / "qc_trim_all70_and_mock.py"
    spec = importlib.util.spec_from_file_location("qc_trim_all70_and_mock", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def scan_pair(args) -> dict:
    """Stream a FASTQ pair once and collect Stage 1 validation metrics."""
    sid, r1, r2, max_reads = args
    r1, r2 = Path(r1), Path(r2)
    res = {
        "sample_id": sid,
        "r1": config.rel(r1),
        "r2": config.rel(r2),
        "files_exist": r1.exists() and r2.exists(),
        "gzip_valid": False,
        "pair_sync_ok": False,
        "reads": 0,
        "r1_len_min": 0,
        "r1_len_max": 0,
        "r2_len_min": 0,
        "r2_len_max": 0,
        "reads_with_N": 0,
        "r1_meanQ_head": 0.0,
        "r1_meanQ_tail": 0.0,
        "r2_meanQ_head": 0.0,
        "r2_meanQ_tail": 0.0,
    }
    if not res["files_exist"]:
        return res
    n = nN = 0
    l1 = [10**9, 0]
    l2 = [10**9, 0]
    q = {"r1h": [0, 0], "r1t": [0, 0], "r2h": [0, 0], "r2t": [0, 0]}
    sync = True
    try:
        with gzip.open(r1, "rt") as f1, gzip.open(r2, "rt") as f2:
            while True:
                h1, h2 = f1.readline(), f2.readline()
                if not h1 or not h2:
                    if h1 or h2:
                        sync = False
                    break
                s1 = f1.readline().strip()
                f1.readline()
                q1 = f1.readline().strip()
                s2 = f2.readline().strip()
                f2.readline()
                q2 = f2.readline().strip()
                k1 = re.sub(r"([/.][12])$", "", h1.split()[0])
                k2 = re.sub(r"([/.][12])$", "", h2.split()[0])
                if k1 != k2:
                    sync = False
                n += 1
                l1 = [min(l1[0], len(s1)), max(l1[1], len(s1))]
                l2 = [min(l2[0], len(s2)), max(l2[1], len(s2))]
                if "N" in s1 or "N" in s2:
                    nN += 1
                if n <= 25000:
                    r1_cut = max(len(q1) - 30, 1)
                    r2_cut = max(len(q2) - 50, 1)
                    for key, qs in (
                        ("r1h", q1[:r1_cut]),
                        ("r1t", q1[r1_cut:]),
                        ("r2h", q2[:r2_cut]),
                        ("r2t", q2[r2_cut:]),
                    ):
                        if qs:
                            q[key][0] += sum(ord(c) - 33 for c in qs)
                            q[key][1] += len(qs)
                if max_reads and n >= max_reads:
                    break
        res["gzip_valid"] = True
    except (OSError, EOFError, UnicodeDecodeError):
        return res
    res.update({
        "pair_sync_ok": sync,
        "reads": n,
        "reads_with_N": nN,
        "r1_len_min": l1[0] if n else 0,
        "r1_len_max": l1[1],
        "r2_len_min": l2[0] if n else 0,
        "r2_len_max": l2[1],
        "r1_meanQ_head": round(q["r1h"][0] / max(q["r1h"][1], 1), 2),
        "r1_meanQ_tail": round(q["r1t"][0] / max(q["r1t"][1], 1), 2),
        "r2_meanQ_head": round(q["r2h"][0] / max(q["r2h"][1], 1), 2),
        "r2_meanQ_tail": round(q["r2t"][0] / max(q["r2t"][1], 1), 2),
    })
    return res


def classify(row: dict, kind: str, expected_reads: int | None = None) -> tuple[str, str]:
    if not row["files_exist"]:
        return "FAIL_QC", "FASTQ file(s) missing"
    if not row["gzip_valid"]:
        return "FAIL_QC", "corrupt gzip/FASTQ stream"
    if not row["pair_sync_ok"]:
        return "FAIL_QC", "R1/R2 read counts or headers out of sync"
    if row["reads"] < MIN_DEPTH:
        return "REVIEW_REQUIRED", f"only {row['reads']} read pairs (< {MIN_DEPTH})"
    if kind in ("trimmed", "trimmomatic_paired"):
        uniform = (
            row["r1_len_min"] == row["r1_len_max"] == TRUNC_F
            and row["r2_len_min"] == row["r2_len_max"] == TRUNC_R
        )
        if not uniform:
            return (
                "PROCESS_REQUIRED",
                f"variable read lengths R1={row['r1_len_min']}-{row['r1_len_max']} bp, "
                f"R2={row['r2_len_min']}-{row['r2_len_max']} bp (not uniform 230/180 bp required "
                "for cohort_70 parity & fixed-length ASV denoising)",
            )
        if row["reads_with_N"]:
            return "PROCESS_REQUIRED", f"{row['reads_with_N']} pairs still contain ambiguous N bases"
        if expected_reads is not None and row["reads"] != expected_reads:
            return "REVIEW_REQUIRED", f"read count {row['reads']} != manifest {expected_reads}"
        if row.get("pct_retained") is not None and row["pct_retained"] < MIN_RETENTION:
            return "REVIEW_REQUIRED", f"retention {row['pct_retained']}% < {MIN_RETENTION}%"
        return "PASS_UNCHANGED", "verified uniform 230/180 bp, 0 N, synchronized pairs matching manifest"
    reasons = []
    if row["r2_meanQ_tail"] < TAIL_Q_THRESHOLD or row["r1_meanQ_tail"] < TAIL_Q_THRESHOLD:
        reasons.append(
            f"3' Phred decay (R1 tail Q{row['r1_meanQ_tail']}, R2 tail Q{row['r2_meanQ_tail']})"
        )
    if row["reads_with_N"]:
        reasons.append(f"{row['reads_with_N']} pairs with ambiguous N")
    if row["r1_len_max"] > TRUNC_F or row["r2_len_max"] > TRUNC_R:
        reasons.append(f"untrimmed {row['r1_len_max']}/{row['r2_len_max']} bp reads")
    if reasons:
        return "PROCESS_REQUIRED", "; ".join(reasons) + " -> route to 230/180 bp, maxN=0, maxEE=(2,2)"
    return "PASS_UNCHANGED", "raw reads already meet trimming criteria"


def parse_fastqc_zip(zpath: Path) -> dict:
    """Extract module statuses, basic stats, per-base quality, and length distribution from FastQC zip."""
    info: dict = {"zip": zpath.name, "statuses": {}, "basic_stats": {}, "per_base_quality": [], "length_distribution": []}
    if not zpath.exists():
        return info
    with zipfile.ZipFile(zpath) as zf:
        for name in zf.namelist():
            if name.endswith("summary.txt"):
                for ln in zf.read(name).decode().splitlines():
                    parts = ln.split("\t")
                    if len(parts) >= 2:
                        info["statuses"][parts[1].strip()] = parts[0].strip()
            elif name.endswith("fastqc_data.txt"):
                section = None
                for ln in zf.read(name).decode().splitlines():
                    if ln.startswith(">>END_MODULE"):
                        section = None
                    elif ln.startswith(">>"):
                        section = ln[2:].split("\t")[0].strip()
                    elif not ln.startswith("#") and section:
                        parts = ln.split("\t")
                        if section == "Basic Statistics" and len(parts) >= 2:
                            info["basic_stats"][parts[0]] = parts[1]
                        elif section == "Per base sequence quality" and len(parts) >= 2:
                            # base can be "10-14" or "1"
                            b_str = parts[0].split("-")[0]
                            try:
                                info["per_base_quality"].append({
                                    "base": int(b_str),
                                    "label": parts[0],
                                    "mean": float(parts[1]),
                                    "median": float(parts[2]),
                                    "q25": float(parts[3]),
                                    "q75": float(parts[4]),
                                })
                            except ValueError:
                                pass
                        elif section == "Sequence Length Distribution" and len(parts) >= 2:
                            b_str = parts[0].split("-")[0]
                            try:
                                info["length_distribution"].append({
                                    "length": int(b_str),
                                    "label": parts[0],
                                    "count": float(parts[1]),
                                })
                            except ValueError:
                                pass
    return info


def audit_uploaded_mock12() -> dict:
    """Audit the user-uploaded Mock12/ FastQC, MultiQC & Trimmomatic outputs."""
    up = config.MOCK12_UPLOAD_DIR
    audit: dict = {"present": up.exists()}
    if not up.exists():
        return audit

    stats_txt = config.MOCK_TRIMMOMATIC_STATS.read_text() if config.MOCK_TRIMMOMATIC_STATS.exists() else ""
    trimmomatic_stats = {}
    for ln in stats_txt.splitlines():
        if ":" in ln:
            k, v = ln.split(":", 1)
            k_clean = re.sub(r"[^a-z0-9]+", "_", k.strip().lower()).strip("_")
            try:
                trimmomatic_stats[k_clean] = float(v.strip()) if "." in v else int(v.strip())
            except ValueError:
                trimmomatic_stats[k_clean] = v.strip()
    audit["trimmomatic_summary"] = trimmomatic_stats

    fqc = {
        "before_forward": parse_fastqc_zip(up / "FASTQC" / "before_trimming" / "mock-forward-read_fastqc.zip"),
        "before_reverse": parse_fastqc_zip(up / "FASTQC" / "before_trimming" / "mock-reverse-read_fastqc.zip"),
        "after_paired_forward": parse_fastqc_zip(up / "FASTQC" / "after_trimming" / "mock-forward.trim_fastqc.zip"),
        "after_paired_reverse": parse_fastqc_zip(up / "FASTQC" / "after_trimming" / "mock-reverse.trim_fastqc.zip"),
        "after_unpaired_forward": parse_fastqc_zip(up / "FASTQC" / "after_trimming" / "mock-forward.unpaired_fastqc.zip"),
        "after_unpaired_reverse": parse_fastqc_zip(up / "FASTQC" / "after_trimming" / "mock-reverse.unpaired_fastqc.zip"),
    }
    audit["fastqc"] = fqc
    audit["multiqc_reports_verified"] = {
        "before_html": (up / "FASTQC" / "before_trimming" / "multiqc_report.html").exists(),
        "after_html": (up / "FASTQC" / "after_trimming" / "multiqc_report.html").exists(),
    }

    # Count how many Trimmomatic surviving pairs also meet >=230/180 overlap length vs shorter fragments
    if config.MOCK_TRIMMOMATIC_R1.exists() and config.MOCK_TRIMMOMATIC_R2.exists():
        total = ge_230_180 = sum_ge_273 = has_n = 0
        with gzip.open(config.MOCK_TRIMMOMATIC_R1, "rt") as f1, gzip.open(config.MOCK_TRIMMOMATIC_R2, "rt") as f2:
            while True:
                h1, h2 = f1.readline(), f2.readline()
                if not h1 or not h2:
                    break
                s1 = f1.readline().strip(); f1.readline(); f1.readline()
                s2 = f2.readline().strip(); f2.readline(); f2.readline()
                total += 1
                if "N" in s1 or "N" in s2:
                    has_n += 1
                if len(s1) >= TRUNC_F and len(s2) >= TRUNC_R:
                    ge_230_180 += 1
                if len(s1) + len(s2) >= 273:  # >= 20 bp overlap across 253-bp V4 insert
                    sum_ge_273 += 1
        audit["trimmomatic_paired_deep_scan"] = {
            "paired_reads_verified": total,
            "reads_with_N": has_n,
            "pairs_meeting_230_180_bp": ge_230_180,
            "pct_meeting_230_180_bp": round(100.0 * ge_230_180 / max(total, 1), 2),
            "pairs_with_20bp_v4_overlap_ge273bp": sum_ge_273,
            "pct_with_20bp_v4_overlap": round(100.0 * sum_ge_273 / max(total, 1), 2),
        }

    (config.QC_OUT / "mock12_trimmomatic_fastqc_audit.json").write_text(json.dumps(audit, indent=2))
    return audit


def trim_mock(force: bool = False) -> dict:
    """Trim Extreme.1 to uniform 230/180 bp, maxN=0, maxEE=(2,2) matching cohort_70."""
    mod = _load_trim_module()
    job = (
        "Extreme.1", "mock-12", "Mock_27_Strains", "SRR2990088", "Mock",
        config.rel(config.MOCK_RAW_R1), config.rel(config.MOCK_RAW_R2),
        2040485, TRUNC_F, TRUNC_R, MAX_EE, MAX_EE, force,
    )
    res = mod.process_one(job)
    res.pop("reused_existing", None)
    pd.DataFrame([res]).to_csv(config.QC_OUT / "02_trimming_retention_mock_12.csv", index=False)
    pd.DataFrame([{
        "sample_id": "Extreme.1",
        "forward_fastq_filename": "mock-forward-read.fastq.gz",
        "reverse_fastq_filename": "mock-reverse-read.fastq.gz",
        "forward_path_or_URL": res["trimmed_r1_path"],
        "reverse_path_or_URL": res["trimmed_r2_path"],
        "read_layout": "paired-end",
        "target_region": "16S V4 (515F-806R)",
        "primer_forward": "GTGCCAGCMGCCGCGGTAA",
        "primer_reverse": "GGACTACHVGGGTWTCTAAT",
        "fastq_verified": "Yes",
        "metadata_match": "Yes",
        "included_in_pilot": "No",
        "notes": f"Mock-12 (27 strains) | Trimmed 230/180 bp | {res['kept_pairs']:,}/{res['raw_pairs']:,} pairs ({res['pct_retained']}%)",
    }]).to_csv(config.MOCK_TRIMMED_MANIFEST, index=False)
    return res


def route_samples(workers: int = config.THREADS) -> pd.DataFrame:
    """Assess raw cohort_70, trimmed cohort_70, raw mock_12, Trimmomatic mock_12, and fixed-230/180 mock_12."""
    drive_man = pd.read_csv(config.DRIVE_FASTQ_MANIFEST)
    trim_man = pd.read_csv(config.TRIMMED_MANIFEST)
    trim_sum = pd.read_csv(config.TRIM_SUMMARY).set_index("sample_id")
    jobs, meta = [], []
    for r in drive_man.itertuples():
        r1 = config.REPO_ROOT / r.forward_path_or_URL
        r2 = config.REPO_ROOT / r.reverse_path_or_URL
        jobs.append((r.sample_id, r1, r2, None))
        meta.append(("cohort_70", "raw", None, None))
    for r in trim_man.itertuples():
        jobs.append((r.sample_id, config.REPO_ROOT / r.forward_path_or_URL, config.REPO_ROOT / r.reverse_path_or_URL, None))
        s = trim_sum.loc[r.sample_id]
        meta.append(("cohort_70", "trimmed", int(s["kept_pairs"]), float(s["pct_retained"])))

    jobs.append(("Extreme.1", config.MOCK_RAW_R1, config.MOCK_RAW_R2, None))
    meta.append(("mock_12", "raw", 2040485, 100.0))

    if config.MOCK_TRIMMOMATIC_R1.exists():
        jobs.append(("Extreme.1", config.MOCK_TRIMMOMATIC_R1, config.MOCK_TRIMMOMATIC_R2, None))
        meta.append(("mock_12", "trimmomatic_paired", 2012642, 98.64))

    trimmed_r1 = config.QC_DIR / "trimmed_fastq" / "Extreme.1" / "mock-forward-read.fastq.gz"
    if trimmed_r1.exists():
        mres = pd.read_csv(config.QC_OUT / "02_trimming_retention_mock_12.csv").iloc[0]
        jobs.append(("Extreme.1", trimmed_r1, trimmed_r1.with_name("mock-reverse-read.fastq.gz"), None))
        meta.append(("mock_12", "trimmed", int(mres["kept_pairs"]), float(mres["pct_retained"])))

    with ProcessPoolExecutor(max_workers=workers) as pool:
        scans = list(pool.map(scan_pair, jobs))

    rows = []
    for scan, (dataset, kind, expected, pct) in zip(scans, meta):
        scan.update({"dataset": dataset, "input_stage": kind, "expected_reads": expected, "pct_retained": pct})
        status, reason = classify(scan, kind, expected)
        scan["qc_status"], scan["qc_reason"] = status, reason
        rows.append(scan)

    cols = [
        "dataset", "sample_id", "input_stage", "qc_status", "qc_reason", "reads", "expected_reads",
        "pct_retained", "files_exist", "gzip_valid", "pair_sync_ok", "reads_with_N",
        "r1_len_min", "r1_len_max", "r2_len_min", "r2_len_max",
        "r1_meanQ_head", "r1_meanQ_tail", "r2_meanQ_head", "r2_meanQ_tail", "r1", "r2",
    ]
    return pd.DataFrame(rows)[cols]


def run(force: bool = False) -> list:
    config.ensure_dirs()
    results = []
    out = config.QC_OUT
    trimmed_r1 = config.QC_DIR / "trimmed_fastq" / "Extreme.1" / "mock-forward-read.fastq.gz"

    results.append(run_cached(
        "qc_trim_mock_12",
        out / "mock_trim",
        [config.MOCK_RAW_R1, config.MOCK_RAW_R2, config.REPO_ROOT / "scripts" / "qc_trim_all70_and_mock.py"],
        {"truncLen": [TRUNC_F, TRUNC_R], "maxEE": [MAX_EE, MAX_EE], "maxN": 0},
        [trimmed_r1, config.MOCK_TRIMMED_MANIFEST, out / "02_trimming_retention_mock_12.csv"],
        lambda: {"trim": trim_mock(force=force)},
        force=force,
    ))

    if config.MOCK12_UPLOAD_DIR.exists():
        results.append(run_cached(
            "qc_audit_uploaded_mock12",
            out / "mock12_upload_audit",
            [config.MOCK_TRIMMOMATIC_STATS, config.MOCK_TRIMMOMATIC_R1, config.MOCK_TRIMMOMATIC_R2],
            {"audit_v": 1},
            [out / "mock12_trimmomatic_fastqc_audit.json"],
            lambda: {"trimmomatic": audit_uploaded_mock12().get("trimmomatic_summary", {})},
            force=force,
        ))

    def _route():
        df = route_samples()
        df.to_csv(out / "qc_routing_decisions.csv", index=False)
        summ = df.groupby(["dataset", "input_stage", "qc_status"]).size().reset_index(name="n_samples")
        summ.to_csv(out / "qc_routing_summary.csv", index=False)

        # Build head-to-head Mock-12 QC comparison table (Raw vs Trimmomatic vs Fixed 230/180)
        mdf = df[df["dataset"] == "mock_12"].copy()
        mdf.to_csv(out / "mock12_qc_comparison.csv", index=False)
        return {"summary": summ.to_dict("records")}

    route_inputs = [config.DRIVE_FASTQ_MANIFEST, config.TRIMMED_MANIFEST, config.TRIM_SUMMARY, trimmed_r1]
    if config.MOCK_TRIMMOMATIC_STATS.exists():
        route_inputs.append(config.MOCK_TRIMMOMATIC_STATS)
    results.append(run_cached(
        "qc_routing",
        out / "routing",
        route_inputs,
        {"MIN_DEPTH": MIN_DEPTH, "MIN_RETENTION": MIN_RETENTION, "TAIL_Q": TAIL_Q_THRESHOLD, "v": 3},
        [out / "qc_routing_decisions.csv", out / "qc_routing_summary.csv", out / "mock12_qc_comparison.csv"],
        _route,
        force=force,
    ))
    return results


if __name__ == "__main__":
    for r in run(force="--force" in sys.argv):
        print(r.step, r.status, f"({r.runtime_s:.1f}s)", r.message)
