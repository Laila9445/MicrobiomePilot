r"""Trim all 70 cohort_70 IBD/Control patients (24 pilot + 46 discovery) PLUS mock-12 (Extreme.1)
into ONE unified folder: `quality control/trimmed_fastq/<sample_id>/` (71 sample folders = 142 .fastq.gz files).

Skips re-trimming any of the 24 pilot samples already present & verified unless `--force` is passed,
while recording full retention statistics across all 71 paired-end samples (`70 patients + Extreme.1`)
and writing unified trimmed manifests:
  - quality control/trimmed_all70_manifest.csv  (includes `included_in_pilot` Yes/No column!)
  - quality control/trimmed_mock12_manifest.csv
  - quality control/02_trimming_retention_all70_plus_mock.csv
"""
import argparse
import gzip
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
QC_DIR = ROOT / "quality control"
TRIM_ROOT = QC_DIR / "trimmed_fastq"
TRIM_ROOT.mkdir(parents=True, exist_ok=True)

ERR_LUT = {chr(q + 33): 10.0 ** (-q / 10.0) for q in range(0, 94)}
Q2_CHARS = {chr(33), chr(34), chr(35)}  # Q = 0, 1, 2


def first_q2_pos(qual: str) -> int:
    for idx, ch in enumerate(qual):
        if ch in Q2_CHARS:
            return idx
    return len(qual)


def count_gz_reads(p: Path) -> int:
    n = 0
    with gzip.open(p, "rt", encoding="ascii") as fh:
        for _ in fh:
            n += 1
    return n // 4


def process_one(job):
    sid, subj, status, sra_run, in_pilot, r1_rel, r2_rel, expected_raw, trunc_f, trunc_r, max_ee_f, max_ee_r, force = job
    r1_in = ROOT / r1_rel
    r2_in = ROOT / r2_rel
    out_dir = TRIM_ROOT / sid
    out_dir.mkdir(parents=True, exist_ok=True)
    r1_out = out_dir / r1_in.name
    r2_out = out_dir / r2_in.name

    # If already trimmed (the 24 pilot samples) and not forced, reuse verified stats from 02_trimming_retention_summary.csv if available
    if not force and r1_out.exists() and r2_out.exists() and r1_out.stat().st_size > 1000 and r2_out.stat().st_size > 1000:
        kept_n1 = count_gz_reads(r1_out)
        kept_n2 = count_gz_reads(r2_out)
        if kept_n1 == kept_n2 and kept_n1 > 0:
            return {
                "sample_id": sid,
                "subject_id": subj,
                "disease_status": status,
                "sra_run": sra_run,
                "included_in_pilot": in_pilot,
                "raw_pairs": expected_raw,
                "kept_pairs": kept_n1,
                "pct_retained": round(100.0 * kept_n1 / expected_raw, 2),
                "dropped_truncQ2_short": -1,  # filled from pilot table below if present
                "dropped_ambig_N": -1,
                "dropped_maxEE": -1,
                "trunc_len_R1": trunc_f,
                "trunc_len_R2": trunc_r,
                "trimmed_r1_path": f"quality control/trimmed_fastq/{sid}/{r1_in.name}",
                "trimmed_r2_path": f"quality control/trimmed_fastq/{sid}/{r2_in.name}",
                "reused_existing": True,
            }

    total_pairs = 0
    dropped_short = 0
    dropped_n = 0
    dropped_ee = 0
    kept_pairs = 0
    lut = ERR_LUT

    with (
        gzip.open(r1_in, "rt", encoding="ascii") as f1,
        gzip.open(r2_in, "rt", encoding="ascii") as f2,
        gzip.open(r1_out, "wt", encoding="ascii", compresslevel=6) as o1,
        gzip.open(r2_out, "wt", encoding="ascii", compresslevel=6) as o2,
    ):
        while True:
            h1 = f1.readline()
            h2 = f2.readline()
            if not h1 or not h2:
                break
            s1 = f1.readline().rstrip("\r\n")
            f1.readline()
            q1 = f1.readline().rstrip("\r\n")

            s2 = f2.readline().rstrip("\r\n")
            f2.readline()
            q2 = f2.readline().rstrip("\r\n")

            total_pairs += 1

            if first_q2_pos(q1) < trunc_f or first_q2_pos(q2) < trunc_r:
                dropped_short += 1
                continue

            s1_t, q1_t = s1[:trunc_f], q1[:trunc_f]
            s2_t, q2_t = s2[:trunc_r], q2[:trunc_r]

            if ("N" in s1_t) or ("N" in s2_t):
                dropped_n += 1
                continue

            if sum(lut[c] for c in q1_t) > max_ee_f:
                dropped_ee += 1
                continue
            if sum(lut[c] for c in q2_t) > max_ee_r:
                dropped_ee += 1
                continue

            o1.write(f"{h1}{s1_t}\n+\n{q1_t}\n")
            o2.write(f"{h2}{s2_t}\n+\n{q2_t}\n")
            kept_pairs += 1

    return {
        "sample_id": sid,
        "subject_id": subj,
        "disease_status": status,
        "sra_run": sra_run,
        "included_in_pilot": in_pilot,
        "raw_pairs": total_pairs,
        "kept_pairs": kept_pairs,
        "pct_retained": round(100.0 * kept_pairs / total_pairs, 2) if total_pairs else 0.0,
        "dropped_truncQ2_short": dropped_short,
        "dropped_ambig_N": dropped_n,
        "dropped_maxEE": dropped_ee,
        "trunc_len_R1": trunc_f,
        "trunc_len_R2": trunc_r,
        "trimmed_r1_path": f"quality control/trimmed_fastq/{sid}/{r1_in.name}",
        "trimmed_r2_path": f"quality control/trimmed_fastq/{sid}/{r2_in.name}",
        "reused_existing": False,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trunc-f", type=int, default=230)
    ap.add_argument("--trunc-r", type=int, default=180)
    ap.add_argument("--max-ee-f", type=float, default=2.0)
    ap.add_argument("--max-ee-r", type=float, default=2.0)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    meta70 = pd.read_csv(ROOT / "data/ibd/metadata/cohort_70_metadata.csv")
    man70 = pd.read_csv(ROOT / "data/ibd/cohort_70_manifest.csv")

    jobs = []
    # Put mock-12 FIRST so ProcessPoolExecutor starts the 2.04M-pair job immediately on worker 1!
    jobs.append((
        "Extreme.1", "mock-12", "Mock_27_Strains", "SRR2990088", "Mock",
        "data/mock/mock-12/Extreme.1/mock-forward-read.fastq.gz",
        "data/mock/mock-12/Extreme.1/mock-reverse-read.fastq.gz",
        2040485, args.trunc_f, args.trunc_r, args.max_ee_f, args.max_ee_r, args.force,
    ))
    for i in range(len(meta70)):
        m = meta70.iloc[i]
        f = man70.iloc[i]
        jobs.append((
            m["sample_id"], m["subject_id"], m["disease_status"], m["sra_run"], m["included_in_pilot"],
            f["forward_path_or_URL"], f["reverse_path_or_URL"],
            int(m["read_pairs"]), args.trunc_f, args.trunc_r, args.max_ee_f, args.max_ee_r, args.force,
        ))

    with ProcessPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(process_one, jobs))

    # Order: 70 IBD/Control patients (Pilot 24 first, then +46 Discovery), followed by Extreme.1 Mock
    res_df = pd.DataFrame(results)
    pilot_prev_path = QC_DIR / "02_trimming_retention_summary.csv"
    if pilot_prev_path.exists():
        prev = pd.read_csv(pilot_prev_path).set_index("sample_id")
        for idx, row in res_df.iterrows():
            if row["reused_existing"] and row["sample_id"] in prev.index:
                p = prev.loc[row["sample_id"]]
                res_df.loc[idx, "dropped_truncQ2_short"] = int(p["dropped_truncQ2_short"])
                res_df.loc[idx, "dropped_ambig_N"] = int(p["dropped_ambig_N"])
                res_df.loc[idx, "dropped_maxEE"] = int(p["dropped_maxEE"])

    res_ibd = res_df[res_df["sample_id"] != "Extreme.1"].reset_index(drop=True)
    res_mock = res_df[res_df["sample_id"] == "Extreme.1"].reset_index(drop=True)
    res_all = pd.concat([res_ibd, res_mock], ignore_index=True).drop(columns=["reused_existing"])

    res_all.to_csv(QC_DIR / "02_trimming_retention_all70_plus_mock.csv", index=False)

    # Write unified trimmed manifest for all 70 patients (with included_in_pilot Yes/No) + mock12
    tman70 = man70.copy()
    tman70["forward_path_or_URL"] = res_ibd["trimmed_r1_path"].values
    tman70["reverse_path_or_URL"] = res_ibd["trimmed_r2_path"].values
    tman70["notes"] = [
        f"{'Pilot 24' if r.included_in_pilot == 'Yes' else 'Discovery +46'} | Trimmed 230/180 bp | {r.kept_pairs:,}/{r.raw_pairs:,} pairs ({r.pct_retained}%)"
        for r in res_ibd.itertuples()
    ]
    tman70.to_csv(QC_DIR / "trimmed_cohort_70_manifest.csv", index=False)

    mk_r = res_mock.iloc[0]
    pd.DataFrame([{
        "sample_id": "Extreme.1",
        "forward_fastq_filename": "mock-forward-read.fastq.gz",
        "reverse_fastq_filename": "mock-reverse-read.fastq.gz",
        "forward_path_or_URL": mk_r["trimmed_r1_path"],
        "reverse_path_or_URL": mk_r["trimmed_r2_path"],
        "read_layout": "paired-end",
        "target_region": "16S V4 (515F-806R)",
        "fastq_verified": "Yes",
        "notes": f"Mock-12 (27 strains) | Trimmed 230/180 bp | {mk_r['kept_pairs']:,}/{mk_r['raw_pairs']:,} pairs ({mk_r['pct_retained']}%)",
    }]).to_csv(QC_DIR / "trimmed_mock_12_manifest.csv", index=False)

    print("=== Summary by Group Across All 70 Patients + Mock-12 ===")
    print(res_all.groupby("disease_status").agg(
        n_samples=("sample_id", "count"),
        raw_pairs=("raw_pairs", "sum"),
        kept_pairs=("kept_pairs", "sum"),
        mean_pct=("pct_retained", "mean"),
        min_pct=("pct_retained", "min"),
        max_pct=("pct_retained", "max"),
    ).round(2).to_string())
    print(f"\nUnified trimmed_fastq folders count: {len([d for d in TRIM_ROOT.iterdir() if d.is_dir()])} (70 IBD/Control + 1 Mock Extreme.1 = 71)")


if __name__ == "__main__":
    main()
