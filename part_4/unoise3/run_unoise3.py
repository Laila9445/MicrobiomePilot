#!/usr/bin/env python3
"""
Member 4 UNOISE3 component for MicrobiomePilot.
Compatible with Python 3.6+ and VSEARCH 2.7.1+.
Uses only the Python standard library.
"""
import argparse
import csv
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path


def yes(value):
    return str(value or "").strip().lower() in ("yes", "y", "true", "1")


def count_fastq(path):
    count = 0
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(str(path), "rt") as handle:
        for i, _ in enumerate(handle):
            if i % 4 == 0:
                count += 1
    return count


def count_fasta(path):
    count = 0
    with open(str(path), "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def safe_vsearch_sample(sample_id):
    return "".join(ch if ch.isalnum() or ch == "_" else "_" for ch in sample_id)


def append_sample_label(source, destination, sample_id):
    """Append FASTA records with VSEARCH-compatible alphanumeric sample labels."""
    vlabel = safe_vsearch_sample(sample_id)
    with open(str(source), "rt") as src, open(str(destination), "a") as dst:
        for line in src:
            if line.startswith(">"):
                header = line[1:].strip().split()[0]
                # Replace any prior sample annotation to avoid duplicate labels.
                header = header.split(";sample=")[0]
                dst.write(">{0};sample={1};\n".format(header, vlabel))
            else:
                dst.write(line)


def run_command(args, log_path):
    with open(str(log_path), "wt") as log:
        log.write("$ " + " ".join(str(x) for x in args) + "\n\n")
        log.flush()
        subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, check=True)


def load_samples(manifest, project_root, dataset, limit):
    with open(str(manifest), "rt", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if dataset == "pilot":
        rows = [r for r in rows if yes(r.get("included_in_pilot"))]
    elif dataset == "cohort_70":
        rows = [r for r in rows if yes(r.get("metadata_match", "Yes")) and yes(r.get("fastq_verified", "Yes"))]
    elif dataset in ("mock_12", "all"):
        rows = [r for r in rows if yes(r.get("fastq_verified", "Yes"))]
    else:
        raise ValueError("dataset must be 'pilot', 'cohort_70', 'mock_12', or 'all'")

    selected = []
    seen = set()
    for row in rows:
        sample = (row.get("sample_id") or "").strip()
        if not sample or sample in seen:
            continue
        seen.add(sample)
        raw_r1 = row.get("forward_path_or_URL") or ""
        raw_r2 = row.get("reverse_path_or_URL") or ""
        r1 = Path(raw_r1) if Path(raw_r1).is_absolute() else (project_root / raw_r1)
        r2 = Path(raw_r2) if Path(raw_r2).is_absolute() else (project_root / raw_r2)
        if not r1.is_file() or not r2.is_file():
            raise FileNotFoundError(
                "FASTQ missing for {0}: R1={1}, R2={2}".format(sample, r1, r2)
            )
        selected.append((sample, r1, r2))
    if limit:
        selected = selected[:limit]
    if not selected:
        raise RuntimeError("No samples selected. Check the manifest and dataset selection.")
    return selected


def main():
    parser = argparse.ArgumentParser(
        description="Run paired-end VSEARCH UNOISE3 for MicrobiomePilot Member 4."
    )
    parser.add_argument("--project-root", default=".", help="MicrobiomePilot repository root")
    parser.add_argument("--manifest", default="quality control/trimmed_fastq_manifest.csv")
    parser.add_argument("--dataset", choices=("pilot", "cohort_70", "mock_12", "all"), default="pilot")
    parser.add_argument("--out", default=None, help="Explicit output directory override")
    parser.add_argument("--limit", type=int, default=0, help="Process only first N selected samples")
    parser.add_argument("--vsearch", default="vsearch", help="VSEARCH executable")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--maxee", type=float, default=1.0)
    parser.add_argument("--minsize", type=int, default=8)
    parser.add_argument("--unoise-alpha", type=float, default=2.0)
    parser.add_argument("--map-id", type=float, default=0.97)
    parser.add_argument("--keep-work", action="store_true", help="Retain temporary uncompressed FASTQs")
    parser.add_argument("--force", action="store_true", help="Replace this run's output directory")
    args = parser.parse_args()

    root = Path(args.project_root).resolve()
    manifest = Path(args.manifest)
    if not manifest.is_absolute():
        manifest = root / manifest
    if not manifest.is_file():
        raise FileNotFoundError("Manifest not found: {0}".format(manifest))

    vsearch_path = shutil.which(args.vsearch) or shutil.which(args.vsearch + ".exe")
    if not vsearch_path:
        raise RuntimeError("VSEARCH executable not found: {0}".format(args.vsearch))

    version = subprocess.check_output([vsearch_path, "--version"], universal_newlines=True).strip()
    samples = load_samples(manifest, root, args.dataset, args.limit)

    run_name = args.dataset
    if args.limit:
        run_name += "_limit{0}".format(args.limit)
    outdir = Path(args.out).resolve() if args.out else (root / "part_4" / "results" / run_name)
    if outdir.exists():
        if not args.force:
            raise RuntimeError(
                "Output directory already exists: {0}. Use --force to replace it.".format(outdir)
            )
        shutil.rmtree(str(outdir))

    work = outdir / "work"
    logs = outdir / "logs"
    work.mkdir(parents=True)
    logs.mkdir(parents=True)

    combined = work / "all_samples_filtered.fasta"
    combined.write_text("", encoding="utf-8")
    tracking = []

    print("VSEARCH: {0}".format(version))
    print("Dataset: {0} | Samples: {1}".format(args.dataset, len(samples)))
    print("Output: {0}".format(outdir))

    for index, (sample, r1, r2) in enumerate(samples, 1):
        print("[{0}/{1}] Processing {2}".format(index, len(samples), sample))
        sample_dir = work / sample
        sample_dir.mkdir()

        r1_uncompressed = sample_dir / "R1.fastq"
        r2_uncompressed = sample_dir / "R2.fastq"

        for source, destination in [
            (r1, r1_uncompressed),
            (r2, r2_uncompressed)
        ]:
            with gzip.open(str(source), "rb") as src:
                with open(str(destination), "wb") as dst:
                    while True:
                        chunk = src.read(1024 * 1024)
                        if not chunk:
                            break
                        dst.write(chunk)

        merged = sample_dir / "merged.fastq"
        filtered = sample_dir / "filtered.fasta"

        merge_cmd = [
            vsearch_path, "--fastq_mergepairs", str(r1_uncompressed),
            "--reverse", str(r2_uncompressed), "--fastqout", str(merged),
            "--threads", str(args.threads)
        ]
        run_command(merge_cmd, logs / (sample + "_merge.log"))

        filter_cmd = [
            vsearch_path, "--fastq_filter", str(merged),
            "--fastq_maxee", str(args.maxee),
            "--fastaout", str(filtered)
        ]
        run_command(filter_cmd, logs / (sample + "_filter.log"))

        append_sample_label(filtered, combined, sample)
        tracking.append({
            "sample_id": sample,
            "input_pairs": count_fastq(r1),
            "merged_reads": count_fastq(merged),
            "filtered_reads": count_fasta(filtered)
        })

    derep = work / "all_samples_dereplicated.fasta"
    sorted_derep = work / "all_samples_dereplicated_sorted.fasta"
    zotus_raw = outdir / "zotus_pre_chimera.fasta"
    zotus_clean = outdir / "zotus_no_chimeras.fasta"
    chimeras = outdir / "chimeras.fasta"
    uchime_report = outdir / "uchime3_report.tsv"
    table = outdir / "zotu_table.tsv"

    run_command([
        vsearch_path, "--derep_fulllength", str(combined),
        "--output", str(derep), "--sizeout"
    ], logs / "dereplication.log")

    run_command([
        vsearch_path, "--sortbysize", str(derep),
        "--output", str(sorted_derep)
    ], logs / "sort_by_abundance.log")

    run_command([
        vsearch_path, "--cluster_unoise", str(sorted_derep),
        "--centroids", str(zotus_raw),
        "--minsize", str(args.minsize),
        "--unoise_alpha", str(args.unoise_alpha),
        "--sizein", "--sizeout", "--relabel", "Zotu_"
    ], logs / "unoise3.log")

    run_command([
        vsearch_path, "--uchime3_denovo", str(zotus_raw),
        "--nonchimeras", str(zotus_clean),
        "--chimeras", str(chimeras),
        "--uchimeout", str(uchime_report)
    ], logs / "uchime3.log")

    if count_fasta(zotus_clean) == 0:
        raise RuntimeError("No non-chimeric ZOTUs were produced; inspect logs before continuing.")

    run_command([
        vsearch_path, "--usearch_global", str(combined),
        "--db", str(zotus_clean),
        "--id", str(args.map_id),
        "--otutabout", str(table),
        "--threads", str(args.threads)
    ], logs / "sample_abundance_mapping.log")

    # Restore exact sample_id labels (e.g., Extreme_1 -> Extreme.1) and strip ;size= into clean FASTA
    smap = {safe_vsearch_sample(s[0]): s[0] for s in samples}
    tlines = table.read_text(encoding="utf-8").splitlines()
    if tlines:
        hdr = tlines[0].split("\t")
        hdr = [hdr[0]] + [smap.get(c, c) for c in hdr[1:]]
        tlines[0] = "\t".join(hdr)
        table.write_text("\n".join(tlines) + "\n", encoding="utf-8")

    zotus_stripped = outdir / "zotus_clean_headers.fasta"
    with open(str(zotus_clean), "rt") as fin, open(str(zotus_stripped), "wt") as fout:
        for ln in fin:
            if ln.startswith(">"):
                fout.write(">" + ln[1:].strip().split(";")[0].split()[0] + "\n")
            else:
                fout.write(ln)

    with open(str(outdir / "read_tracking.csv"), "wt", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=("sample_id", "input_pairs", "merged_reads", "filtered_reads")
        )
        writer.writeheader()
        writer.writerows(tracking)

    def _rel(p):
        try:
            return str(p.relative_to(root))
        except ValueError:
            return str(p)

    filtered_total = count_fasta(combined)
    if not args.keep_work and work.exists():
        shutil.rmtree(str(work), ignore_errors=True)

    summary = {
        "component": "Member 4 - VSEARCH UNOISE3",
        "dataset": args.dataset,
        "sample_count": len(samples),
        "samples": [s[0] for s in samples],
        "vsearch_version": version,
        "parameters": {
            "maxee": args.maxee,
            "minsize": args.minsize,
            "unoise_alpha": args.unoise_alpha,
            "mapping_identity": args.map_id,
            "threads": args.threads
        },
        "filtered_read_count": filtered_total,
        "zotu_count_before_chimera_removal": count_fasta(zotus_raw),
        "zotu_count_after_chimera_removal": count_fasta(zotus_clean),
        "chimera_count": count_fasta(chimeras),
        "outputs": {
            "zotu_table": _rel(table),
            "zotu_sequences": _rel(zotus_clean),
            "zotu_sequences_clean_headers": _rel(zotus_stripped),
            "read_tracking": _rel(outdir / "read_tracking.csv"),
            "logs": _rel(logs)
        }
    }
    with open(str(outdir / "run_summary.json"), "wt") as handle:
        json.dump(summary, handle, indent=2)

    print("\nDONE")
    print("ZOTUs after chimera removal: {0}".format(summary["zotu_count_after_chimera_removal"]))
    print("Abundance table: {0}".format(table))
    print("Summary: {0}".format(outdir / "run_summary.json"))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {0}".format(exc), file=sys.stderr)
        sys.exit(1)
