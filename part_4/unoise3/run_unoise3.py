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


def append_sample_label(source, destination, sample_id):
    """Append FASTA records with VSEARCH-compatible sample labels."""
    with open(str(source), "rt") as src, open(str(destination), "a") as dst:
        for line in src:
            if line.startswith(">"):
                header = line[1:].strip().split()[0]
                # Replace any prior sample annotation to avoid duplicate labels.
                header = header.split(";sample=")[0]
                dst.write(">{0};sample={1};\n".format(header, sample_id))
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
        rows = [r for r in rows if yes(r.get("metadata_match")) and yes(r.get("fastq_verified"))]
    else:
        raise ValueError("dataset must be 'pilot' or 'cohort_70'")

    selected = []
    seen = set()
    for row in rows:
        sample = (row.get("sample_id") or "").strip()
        if not sample or sample in seen:
            continue
        seen.add(sample)
        r1 = project_root / (row.get("forward_path_or_URL") or "")
        r2 = project_root / (row.get("reverse_path_or_URL") or "")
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
    parser.add_argument("--dataset", choices=("pilot", "cohort_70"), default="pilot")
    parser.add_argument("--limit", type=int, default=0, help="Process only first N selected samples")
    parser.add_argument("--vsearch", default="vsearch", help="VSEARCH executable")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--maxee", type=float, default=1.0)
    parser.add_argument("--minsize", type=int, default=8)
    parser.add_argument("--unoise-alpha", type=float, default=2.0)
    parser.add_argument("--map-id", type=float, default=0.97)
    parser.add_argument("--force", action="store_true", help="Replace this run's output directory")
    args = parser.parse_args()

    root = Path(args.project_root).resolve()
    manifest = Path(args.manifest)
    if not manifest.is_absolute():
        manifest = root / manifest
    if not manifest.is_file():
        raise FileNotFoundError("Manifest not found: {0}".format(manifest))

    vsearch_path = shutil.which(args.vsearch)
    if not vsearch_path:
        raise RuntimeError("VSEARCH executable not found: {0}".format(args.vsearch))

    version = subprocess.check_output([vsearch_path, "--version"], universal_newlines=True).strip()
    samples = load_samples(manifest, root, args.dataset, args.limit)

    run_name = args.dataset
    if args.limit:
        run_name += "_limit{0}".format(args.limit)
    outdir = root / "part_4" / "results" / run_name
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

    with open(str(outdir / "read_tracking.csv"), "wt", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=("sample_id", "input_pairs", "merged_reads", "filtered_reads")
        )
        writer.writeheader()
        writer.writerows(tracking)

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
        "filtered_read_count": count_fasta(combined),
        "zotu_count_before_chimera_removal": count_fasta(zotus_raw),
        "zotu_count_after_chimera_removal": count_fasta(zotus_clean),
        "chimera_count": count_fasta(chimeras),
        "outputs": {
            "zotu_table": str(table.relative_to(root)),
            "zotu_sequences": str(zotus_clean.relative_to(root)),
            "read_tracking": str((outdir / "read_tracking.csv").relative_to(root)),
            "logs": str(logs.relative_to(root))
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
