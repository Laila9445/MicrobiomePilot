"""Sequence-Processing Adapters, Format-Trap Standardizer & Mock-12 Runner.

Implements Brief Sections 5, 8.A, 8.B, 9 & 12:
1. **Standardizes all 4 ``cohort_70`` sequence tables** into ``results/standardized_inputs/``
   fixing Traps #2, #3 and #4:
   * **Trap #2 (DADA2)**: Fixes blank first CSV header ``,C3001CSC1,...`` ->
     ``dada2_counts.{tsv,csv}`` + ``dada2_rep_clean.fasta`` (``3,605`` ASVs).
   * **Trap #3 (Mothur)**: Transposes ``.dgc.shared`` (``70 x 2,772`` -> ``2,772 x 70``)
     and rewrites ``.rep.fasta`` headers from ``>SRR...\\tOtu0001|...`` to clean
     ``>Otu0001`` (``mothur_counts.{tsv,csv}``, ``mothur_rep_clean.fasta``).
   * **Trap #4a (Deblur)**: Adopts ``EXISTING_VALID`` ``cohort_70`` table
     (``1,816`` 230-bp ESVs), exports ``deblur_rep_clean.fasta`` and short-ID
     ``deblur_rep_alias.fasta`` + ``deblur_feature_map.csv`` for BLAST+.
   * **Trap #4b (UNOISE3)**: Strips ``;size=...`` from ``zotus_no_chimeras.fasta``
     and aligns ``zotu_table.tsv`` to ``unoise3_counts.{tsv,csv}`` +
     ``unoise3_rep_clean.fasta`` (``1,361`` ZOTUs).
2. **Executes ``mock_12`` (``Extreme.1``)** natively across ``DADA2``, ``Mothur``,
   and ``UNOISE3`` (plus a bonus Trimmomatic-paired comparison run on ``UNOISE3``),
   and records ``Deblur`` fresh ``mock_12`` execution as ``NOT_SUPPORTED`` per
   Brief Section 9 / 12.9.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import compatibility, config
from .cache_manager import StepResult, mark_not_supported, run_cached


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].strip()
                buf = []
            else:
                buf.append(line)
        if cur is not None:
            seqs[cur] = "".join(buf).upper()
    return seqs


def write_fasta(records: list[tuple[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as out:
        for fid, seq in records:
            out.write(f">{fid}\n{seq}\n")


def _validate_and_export_counts(df: pd.DataFrame, sample_order: list[str],
                                slug: str, out_dir: Path) -> pd.DataFrame:
    df.index = df.index.astype(str).str.strip()
    df.columns = df.columns.astype(str).str.strip()
    if df.index.duplicated().any():
        raise ValueError(f"{slug}: duplicate feature IDs detected")
    if set(df.columns) != set(sample_order):
        diff = set(df.columns) ^ set(sample_order)
        raise ValueError(f"{slug}: sample_id mismatch vs unified metadata: {diff}")
    df = df[sample_order].copy()
    arr = df.to_numpy()
    if not np.isfinite(arr).all() or (arr < 0).any() or not np.all(arr == np.round(arr)):
        raise ValueError(f"{slug}: count matrix must be finite non-negative integers")
    df = df.astype(int)
    df = df.loc[df.sum(axis=1) > 0]
    if (df.sum(axis=0) == 0).any():
        zero_s = df.columns[df.sum(axis=0) == 0].tolist()
        raise ValueError(f"{slug}: zero-library samples detected: {zero_s}")
    df.index.name = "feature_id"
    df.to_csv(out_dir / f"{slug}_counts.tsv", sep="\t")
    df.to_csv(out_dir / f"{slug}_counts.csv")
    return df


def standardize_cohort_70() -> dict:
    meta = pd.read_csv(config.STD_DIR / "cohort_70_unified_metadata.csv")
    sample_order = meta["sample_id"].astype(str).tolist()
    trim_sum = pd.read_csv(config.TRIM_SUMMARY)
    total_trimmed_pairs = int(trim_sum["kept_pairs"].sum())
    total_raw_pairs = int(trim_sum["raw_pairs"].sum())

    summary_rows = []

    # 1. DADA2 (Trap #2: comma-separated with blank first header)
    dada_raw = pd.read_csv(config.SEQ_INPUTS["DADA2"]["counts"], index_col=0, check_names=False) if False else pd.read_csv(
        config.SEQ_INPUTS["DADA2"]["counts"], index_col=0
    )
    dada_df = _validate_and_export_counts(dada_raw, sample_order, "dada2", config.STD_DIR)
    dada_fa_raw = read_fasta(config.SEQ_INPUTS["DADA2"]["fasta"])
    dada_fa = [(fid.split()[0], dada_fa_raw[fid]) for fid in dada_fa_raw if fid.split()[0] in dada_df.index]
    dada_map = dict(dada_fa)
    assert set(dada_map) == set(dada_df.index), "DADA2 FASTA vs count table ID mismatch"
    write_fasta([(fid, dada_map[fid]) for fid in dada_df.index], config.STD_DIR / "dada2_rep_clean.fasta")

    # 2. Mothur (Trap #3: transposed .shared + >SRR...\tOtu0001|... headers)
    from part_3.mothur.run_mothur import clean_mothur_rep_fasta, transpose_shared

    mothur_mat = transpose_shared(
        config.SEQ_INPUTS["Mothur"]["counts"],
        config.STD_DIR / "mothur_counts_raw.tsv",
        sample_order=sample_order,
    )
    (config.STD_DIR / "mothur_counts_raw.tsv").unlink(missing_ok=True)
    mothur_df = _validate_and_export_counts(mothur_mat, sample_order, "mothur", config.STD_DIR)
    clean_mothur_rep_fasta(
        config.SEQ_INPUTS["Mothur"]["fasta"],
        config.STD_DIR / "mothur_rep_clean.fasta",
        config.STD_DIR / "mothur_rep_header_map.csv",
    )
    mothur_map = {k.split()[0]: v for k, v in read_fasta(config.STD_DIR / "mothur_rep_clean.fasta").items()}
    assert set(mothur_map) == set(mothur_df.index), "Mothur FASTA vs count table ID mismatch"

    # 3. Deblur (Trap #4a: 230-bp DNA sequence is the feature_id)
    deblur_raw = pd.read_csv(config.SEQ_INPUTS["Deblur"]["counts"], sep="\t", index_col=0)
    deblur_df = _validate_and_export_counts(deblur_raw, sample_order, "deblur", config.STD_DIR)
    deblur_seqs = [str(s).strip().upper() for s in deblur_df.index]
    write_fasta(list(zip(deblur_seqs, deblur_seqs)), config.STD_DIR / "deblur_rep_clean.fasta")
    deblur_aliases = [f"DBL_{i:04d}" for i in range(1, len(deblur_seqs) + 1)]
    write_fasta(list(zip(deblur_aliases, deblur_seqs)), config.STD_DIR / "deblur_rep_alias.fasta")
    pd.DataFrame({"alias_id": deblur_aliases, "feature_id": deblur_seqs, "seq_length": [len(s) for s in deblur_seqs]}).to_csv(
        config.STD_DIR / "deblur_feature_map.csv", index=False
    )
    deblur_map = dict(zip(deblur_seqs, deblur_seqs))

    # 4. UNOISE3 (Trap #4b: #OTU ID header + ;size=... suffix in FASTA)
    unoise_raw = pd.read_csv(config.SEQ_INPUTS["UNOISE3"]["counts"], sep="\t", index_col=0)
    unoise_df = _validate_and_export_counts(unoise_raw, sample_order, "unoise3", config.STD_DIR)
    unoise_fa_raw = read_fasta(config.SEQ_INPUTS["UNOISE3"]["fasta"])
    unoise_all = {k.split(";")[0].split()[0]: v for k, v in unoise_fa_raw.items()}
    assert set(unoise_df.index).issubset(set(unoise_all)), "UNOISE3 missing ZOTU sequences in FASTA"
    write_fasta([(fid, unoise_all[fid]) for fid in unoise_df.index], config.STD_DIR / "unoise3_rep_clean.fasta")
    unoise_map = {fid: unoise_all[fid] for fid in unoise_df.index}

    # Build standardized summary + 230-bp prefix index across all 4 methods
    method_tables = [
        ("DADA2", "ASV", dada_df, dada_map, total_trimmed_pairs),
        ("Mothur", "OTU_97", mothur_df, mothur_map, total_trimmed_pairs),
        ("Deblur", "ESV_230bp", deblur_df, deblur_map, total_trimmed_pairs),
        ("UNOISE3", "ZOTU", unoise_df, unoise_map, total_trimmed_pairs),
    ]
    prefix_rows = []
    for method, ftype, df, smap, denom_pairs in method_tables:
        vals = df.to_numpy()
        total_counts = int(vals.sum())
        n_feat, n_samp = df.shape
        sparsity_pct = round(100.0 * float((vals == 0).sum()) / float(vals.size), 2)
        prev_ge10 = int(((vals > 0).mean(axis=1) >= config.PREVALENCE).sum())
        lens = [len(smap[fid]) for fid in df.index]
        for fid in df.index:
            seq = smap[fid]
            prefix_rows.append({
                "sequence_method": method,
                "feature_id": fid,
                "seq_length": len(seq),
                "prefix_230bp": seq[:230],
                "total_abundance": int(df.loc[fid].sum()),
                "prevalence": round(float((df.loc[fid] > 0).mean()), 4),
            })
        summary_rows.append({
            "sequence_method": method,
            "feature_type": ftype,
            "n_samples": n_samp,
            "n_features": n_feat,
            "features_ge10pct_prevalence": prev_ge10,
            "raw_read_pairs": total_raw_pairs,
            "trimmed_input_pairs": denom_pairs,
            "final_table_counts": total_counts,
            "retention_from_trimmed_pct": round(100.0 * total_counts / denom_pairs, 2),
            "retention_from_raw_pct": round(100.0 * total_counts / total_raw_pairs, 2),
            "sparsity_zero_pct": sparsity_pct,
            "median_sample_depth": float(np.median(vals.sum(axis=0))),
            "min_sample_depth": int(vals.sum(axis=0).min()),
            "max_sample_depth": int(vals.sum(axis=0).max()),
            "min_seq_len": int(min(lens)),
            "median_seq_len": float(np.median(lens)),
            "max_seq_len": int(max(lens)),
            "unique_230bp_prefixes": len({smap[fid][:230] for fid in df.index}),
        })

    pd.DataFrame(summary_rows).to_csv(config.STD_DIR / "cohort_70_sequence_processing_summary.csv", index=False)
    pd.DataFrame(prefix_rows).to_csv(config.STD_DIR / "cohort_70_feature_sequences_230bp.csv", index=False)
    return {"cohort_70_methods": summary_rows}


def _run_dada2_mock12(out_dir: Path) -> dict:
    rscript = config.tool("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found")
    cmd = [
        rscript,
        str(config.REPO_ROOT / "part_3" / "dada2" / "run_dada2.R"),
        "--manifest", str(config.MOCK_TRIMMED_MANIFEST),
        "--dataset", "mock_12",
        "--out", str(out_dir),
        "--threads", str(config.THREADS),
    ]
    subprocess.run(cmd, cwd=str(config.REPO_ROOT), check=True)
    # Remove bulky intermediate .rds files to keep results directory lightweight
    for rds in out_dir.glob("*.rds"):
        rds.unlink(missing_ok=True)
    ft = pd.read_csv(out_dir / "feature_table.csv", index_col=0)
    ft.index.name = "feature_id"
    ft.to_csv(out_dir / "dada2_mock12_counts.tsv", sep="\t")
    return {"features": int(ft.shape[0]), "total_counts": int(ft.values.sum())}


def _run_unoise3_mock12(manifest: Path, out_dir: Path, label: str) -> dict:
    cmd = [
        sys.executable,
        str(config.REPO_ROOT / "part_4" / "unoise3" / "run_unoise3.py"),
        "--project-root", str(config.REPO_ROOT),
        "--manifest", str(manifest),
        "--dataset", "mock_12",
        "--out", str(out_dir),
        "--threads", str(config.THREADS),
        "--force",
    ]
    subprocess.run(cmd, cwd=str(config.REPO_ROOT), check=True)
    ft = pd.read_csv(out_dir / "zotu_table.tsv", sep="\t", index_col=0)
    ft.index.name = "feature_id"
    ft.to_csv(out_dir / f"unoise3_{label}_counts.tsv", sep="\t")
    return {"features": int(ft.shape[0]), "total_counts": int(ft.values.sum())}


def _run_mothur_mock12(out_dir: Path) -> dict:
    mothur_exe = config.tool("mothur")
    if not mothur_exe:
        raise RuntimeError("mothur executable not found")
    cmd = [
        sys.executable,
        str(config.REPO_ROOT / "part_3" / "mothur" / "run_mothur.py"),
        "--manifest", str(config.MOCK_TRIMMED_MANIFEST),
        "--out", str(out_dir),
        "--mothur", mothur_exe,
        "--threads", str(config.THREADS),
        "--force",
    ]
    subprocess.run(cmd, cwd=str(config.REPO_ROOT), check=True)
    ft = pd.read_csv(out_dir / "mothur_counts.tsv", sep="\t", index_col=0)
    return {"features": int(ft.shape[0]), "total_counts": int(ft.values.sum())}


def run(force: bool = False) -> list[StepResult]:
    config.ensure_dirs()
    results: list[StepResult] = []

    # Step A: Standardize all 4 cohort_70 feature tables & clean FASTAs
    c70_inputs = [
        config.STD_DIR / "cohort_70_unified_metadata.csv",
        config.SEQ_INPUTS["DADA2"]["counts"],
        config.SEQ_INPUTS["DADA2"]["fasta"],
        config.SEQ_INPUTS["Mothur"]["counts"],
        config.SEQ_INPUTS["Mothur"]["fasta"],
        config.SEQ_INPUTS["Deblur"]["counts"],
        config.SEQ_INPUTS["UNOISE3"]["counts"],
        config.SEQ_INPUTS["UNOISE3"]["fasta"],
    ]
    c70_expected = [
        config.STD_DIR / f"{m}_counts.tsv" for m in ("dada2", "mothur", "deblur", "unoise3")
    ] + [
        config.STD_DIR / f"{m}_rep_clean.fasta" for m in ("dada2", "mothur", "deblur", "unoise3")
    ] + [
        config.STD_DIR / "cohort_70_sequence_processing_summary.csv",
        config.STD_DIR / "cohort_70_feature_sequences_230bp.csv",
    ]
    results.append(run_cached(
        "standardize_cohort_70",
        config.CACHE_DIR / "standardize_cohort_70",
        c70_inputs,
        {"prevalence_ref": config.PREVALENCE, "v": 1},
        c70_expected,
        standardize_cohort_70,
        force=force,
    ))

    # Step B: Mock-12 sequence processing (DADA2, UNOISE3, Mothur, Deblur policy)
    dada_mock_out = config.MOCK_DIR / "dada2"
    results.append(run_cached(
        "mock12_dada2",
        dada_mock_out,
        [config.MOCK_TRIMMED_MANIFEST, config.REPO_ROOT / "part_3" / "dada2" / "run_dada2.R"],
        {"minOverlap": 20, "maxMismatch": 0, "chimera": "consensus"},
        [dada_mock_out / "dada2_mock12_counts.tsv", dada_mock_out / "representative_sequences.fasta"],
        lambda: _run_dada2_mock12(dada_mock_out),
        force=force,
    ))

    unoise_mock_out = config.MOCK_DIR / "unoise3"
    results.append(run_cached(
        "mock12_unoise3",
        unoise_mock_out,
        [config.MOCK_TRIMMED_MANIFEST, config.REPO_ROOT / "part_4" / "unoise3" / "run_unoise3.py"],
        {"maxee": 1.0, "minsize": 8, "unoise_alpha": 2.0, "map_id": 0.97},
        [unoise_mock_out / "unoise3_mock12_counts.tsv", unoise_mock_out / "zotus_clean_headers.fasta"],
        lambda: _run_unoise3_mock12(config.MOCK_TRIMMED_MANIFEST, unoise_mock_out, "mock12"),
        force=force,
    ))

    # Bonus audit: UNOISE3 on user-uploaded Trimmomatic paired reads
    if config.MOCK_TRIMMOMATIC_R1.exists() and config.MOCK_TRIMMOMATIC_R2.exists():
        trimmo_man = config.MOCK_DIR / "trimmomatic_mock_12_manifest.csv"
        pd.DataFrame([{
            "sample_id": "Extreme.1",
            "forward_fastq_filename": config.MOCK_TRIMMOMATIC_R1.name,
            "reverse_fastq_filename": config.MOCK_TRIMMOMATIC_R2.name,
            "forward_path_or_URL": str(config.MOCK_TRIMMOMATIC_R1),
            "reverse_path_or_URL": str(config.MOCK_TRIMMOMATIC_R2),
            "read_layout": "paired-end",
            "fastq_verified": "Yes",
            "metadata_match": "Yes",
        }]).to_csv(trimmo_man, index=False)
        unoise_trimmo_out = config.MOCK_DIR / "unoise3_trimmomatic"
        results.append(run_cached(
            "mock12_unoise3_trimmomatic",
            unoise_trimmo_out,
            [trimmo_man, config.REPO_ROOT / "part_4" / "unoise3" / "run_unoise3.py"],
            {"maxee": 1.0, "minsize": 8, "unoise_alpha": 2.0, "map_id": 0.97, "input": "Trimmomatic"},
            [unoise_trimmo_out / "unoise3_trimmomatic_counts.tsv", unoise_trimmo_out / "zotus_clean_headers.fasta"],
            lambda: _run_unoise3_mock12(trimmo_man, unoise_trimmo_out, "trimmomatic"),
            force=force,
        ))

    mothur_mock_out = config.MOCK_DIR / "mothur"
    if config.tool("mothur"):
        results.append(run_cached(
            "mock12_mothur",
            mothur_mock_out,
            [config.MOCK_TRIMMED_MANIFEST, config.REPO_ROOT / "part_3" / "mothur" / "run_mothur.py"],
            {"cutoff": 0.03, "method": "dgc", "diffs": 2},
            [mothur_mock_out / "mothur_counts.tsv", mothur_mock_out / "mothur_rep_clean.fasta"],
            lambda: _run_mothur_mock12(mothur_mock_out),
            force=force,
        ))
    else:
        results.append(mark_not_supported("mock12_mothur", mothur_mock_out, "mothur binary not installed"))

    can_deblur, reason = compatibility.deblur_fresh_run_policy()
    if not can_deblur:
        results.append(mark_not_supported("mock12_deblur", config.MOCK_DIR / "deblur", reason))

    return results


if __name__ == "__main__":
    for r in run(force="--force" in sys.argv):
        print(r.step, r.status, f"({r.runtime_s:.1f}s)", r.message)
