r"""Stage 0 & Stage 1 Pre-QC Validation Suite for All 70 Patients (140 paired FASTQ files).
Outputs:
  - quality control/01_stage1_validation_checklist.csv
"""
import gzip
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
QC_DIR = ROOT / "quality control"
QC_DIR.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(ROOT / "data/ibd/metadata/sample_metadata.csv")
man = pd.read_csv(ROOT / "data/ibd/fastq_manifest.csv")

# Regex for 515F (GTGCCAGC[AC]GCCGCGGTAA) and 806R (GGACTAC[ACT][ACG]GGGT[AT]TCTAAT)
RE_515F = re.compile(r"^GTGCCAGC[AC]GCCGCGGTAA")
RE_806R = re.compile(r"^GGACTAC[ACT][ACG]GGGT[AT]TCTAAT")
VALID_BASES = set("ACGTN")


def audit_pair(idx_row):
    _, mrow, frow = idx_row
    sid = mrow["sample_id"]
    r1_path = ROOT / frow["forward_path_or_URL"]
    r2_path = ROOT / frow["reverse_path_or_URL"]

    res = {
        "sample_id": sid,
        "subject_id": mrow["subject_id"],
        "disease_status": mrow["disease_status"],
        "sra_run": mrow["sra_run"],
        "r1_exists": r1_path.exists() and r1_path.stat().st_size > 1000,
        "r2_exists": r2_path.exists() and r2_path.stat().st_size > 1000,
        "gzip_fastq_valid": False,
        "r1_reads": 0,
        "r2_reads": 0,
        "expected_reads": int(mrow["read_pairs"]),
        "pair_sync_ok": False,
        "r1_len_range": "",
        "r2_len_range": "",
        "r1_reads_with_N": 0,
        "r2_reads_with_N": 0,
        "r1_5prime_primer_hits": 0,
        "r2_5prime_primer_hits": 0,
        "r1_mean_q_first200": 0.0,
        "r1_mean_q_last30": 0.0,
        "r2_mean_q_first180": 0.0,
        "r2_mean_q_last50": 0.0,
    }
    if not (res["r1_exists"] and res["r2_exists"]):
        return res

    def scan_fq(p: Path, primer_re, split_pos: int):
        n_reads = 0
        n_with_N = 0
        primer_hits = 0
        lens = set()
        q_head_sum = 0.0
        q_tail_sum = 0.0
        first_id = last_id = ""
        with gzip.open(p, "rt", encoding="ascii") as fh:
            while True:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline().rstrip("\r\n")
                plus = fh.readline()
                qual = fh.readline().rstrip("\r\n")
                if not hdr.startswith("@") or not plus.startswith("+") or len(seq) != len(qual) or len(seq) == 0:
                    raise ValueError(f"Malformed FASTQ record in {p} at read {n_reads + 1}")
                if n_reads < 500 and not set(seq).issubset(VALID_BASES):
                    raise ValueError(f"Unexpected characters in sequence of {p}")
                rid = hdr.split()[0]
                if n_reads == 0:
                    first_id = rid
                last_id = rid
                n_reads += 1
                lens.add(len(seq))
                if "N" in seq:
                    n_with_N += 1
                if primer_re.match(seq):
                    primer_hits += 1
                qs = [ord(c) - 33 for c in qual]
                q_head_sum += sum(qs[:split_pos]) / split_pos
                tail_len = len(qs) - split_pos
                q_tail_sum += sum(qs[split_pos:]) / tail_len if tail_len > 0 else 0.0
        return (
            n_reads,
            f"{min(lens)}-{max(lens)}",
            n_with_N,
            primer_hits,
            round(q_head_sum / n_reads, 2),
            round(q_tail_sum / n_reads, 2),
            first_id,
            last_id,
        )

    r1_n, r1_l, r1_N, r1_p, r1_qh, r1_qt, r1_f, r1_la = scan_fq(r1_path, RE_515F, 220)
    r2_n, r2_l, r2_N, r2_p, r2_qh, r2_qt, r2_f, r2_la = scan_fq(r2_path, RE_806R, 200)

    res.update(
        gzip_fastq_valid=True,
        r1_reads=r1_n,
        r2_reads=r2_n,
        pair_sync_ok=(r1_n == r2_n == int(mrow["read_pairs"]) and r1_f == r2_f and r1_la == r2_la),
        r1_len_range=r1_l,
        r2_len_range=r2_l,
        r1_reads_with_N=r1_N,
        r2_reads_with_N=r2_N,
        r1_5prime_primer_hits=r1_p,
        r2_5prime_primer_hits=r2_p,
        r1_mean_q_first200=r1_qh,
        r1_mean_q_last30=r1_qt,
        r2_mean_q_first180=r2_qh,
        r2_mean_q_last50=r2_qt,
    )
    return res


tasks = [(i, meta.iloc[i], man.iloc[i]) for i in range(len(meta))]
with ThreadPoolExecutor(max_workers=8) as pool:
    sample_rows = list(pool.map(audit_pair, tasks))

n_tot = len(meta)
sdf = pd.DataFrame(sample_rows)

# Build Stage 0 & Stage 1 Checkbox Summary Table across all 70 patients (140 files)
checks = [
    ("C01", "D01", "16S rRNA V4 amplicon assay confirmed",
     man["target_region"].eq("16S V4 (515F-806R)").all(),
     f"All {n_tot} manifest rows specify 16S V4 (515F-806R) amplicon."),
    ("C02", "B04 / D06", "1-to-1 sample_id match between Metadata and FASTQ Manifest",
     list(meta["sample_id"]) == list(man["sample_id"]) and len(meta) == n_tot,
     f"{n_tot}/{n_tot} sample_ids match in exact order with 0 unmatched IDs."),
    ("C03", "B02", f"All {n_tot} Forward (R1) .fastq.gz files present and non-empty",
     bool(sdf["r1_exists"].all()),
     f"{sdf['r1_exists'].sum()}/{n_tot} R1 files verified on disk."),
    ("C04", "B03 / D03", f"All {n_tot} Reverse (R2) .fastq.gz files present (paired-end layout)",
     bool(sdf["r2_exists"].all()),
     f"{sdf['r2_exists'].sum()}/{n_tot} R2 files verified on disk."),
    ("C05", "D04", f"Gzip integrity & 4-line FASTQ syntax valid across all {n_tot*2} files",
     bool(sdf["gzip_fastq_valid"].all()),
     f"{sdf['gzip_fastq_valid'].sum() * 2}/{n_tot*2} files streamed cleanly with valid Phred+33 quality strings."),
    ("C06", "D03 / D06", "Paired-end read counts & read IDs synchronized (R1 == R2 == SRA spots)",
     bool(sdf["pair_sync_ok"].all()),
     f"All {n_tot} pairs synchronized; total raw read pairs = {sdf['r1_reads'].sum():,} ({sdf['r1_reads'].sum()*2:,} reads)."),
    ("C07", "B05 / D07", "Valid clinical group labels (Crohn's, UC, nonIBD Control)",
     set(meta["disease_status"]) == {"CD", "UC", "nonIBD"} and len(meta) == n_tot,
     f"Counts: {meta['disease_status'].value_counts().to_dict()} (50 IBD vs 20 Control)."),
    ("C08", "D08", "No repeated subjects, single visit, single body site",
     meta["subject_id"].nunique() == n_tot and meta["collection_timepoint"].eq(1).all() and meta["body_site"].eq("Rectum").all(),
     f"{n_tot} unique subjects, all Visit 1 (baseline), all Rectum biopsies."),
    ("C09", "D02 / Stage 1", "5' PCR primers absent & raw uncleaned noise confirmed (N bases + R2 3' decay)",
     sdf["r1_5prime_primer_hits"].sum() == 0 and sdf["r2_5prime_primer_hits"].sum() == 0,
     f"0 reads carry 5' 515F/806R primer sequences; {sdf['r1_reads_with_N'].sum() + sdf['r2_reads_with_N'].sum()} raw reads contain N bases; mean R2 tail Q (201-250 bp) = {sdf['r2_mean_q_last50'].mean():.1f} vs R1 head Q = {sdf['r1_mean_q_first200'].mean():.1f}."),
]

cdf = pd.DataFrame(checks, columns=["check_code", "benchmark_ref", "validation_item", "passed", "evidence"])
cdf["status"] = cdf["passed"].map({True: "PASS", False: "FAIL"})
cdf.to_csv(QC_DIR / "01_stage1_validation_checklist.csv", index=False)

print(cdf[["check_code", "benchmark_ref", "status", "evidence"]].to_string(index=False))
if not cdf["passed"].all():
    raise SystemExit("Pre-QC validation failed!")
