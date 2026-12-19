#!/usr/bin/env python3

import argparse
import csv
import hashlib
import json
import math
import shlex
import shutil
import subprocess
import sys

from datetime import datetime, timezone
from importlib import metadata as importlib_metadata
from pathlib import Path

import yaml
from biom import load_table


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, data):
    path.write_text(
        json.dumps(data, indent=2, default=str) + "\n",
        encoding="utf-8"
    )


def sha256_file(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()


def read_fasta_lengths(path):
    """Validate FASTA formatting and return record count and lengths."""

    count = 0
    lengths = []
    current_sequence = []

    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_sequence:
                    sequence = "".join(current_sequence)
                    lengths.append(len(sequence))
                    count += 1

                current_sequence = []

            else:
                if not current_sequence and count == 0:
                    # A sequence may only follow a FASTA header.
                    pass

                if not line.startswith(">") and not line:
                    continue

                current_sequence.append(line)

        if current_sequence:
            sequence = "".join(current_sequence)
            lengths.append(len(sequence))
            count += 1

    if count == 0:
        raise ValueError("No FASTA sequences found.")

    if any(length == 0 for length in lengths):
        raise ValueError("An empty FASTA sequence was found.")

    return count, lengths


def validate_fasta(path, expected_length):
    """Require every sequence in a sample FASTA to have one exact length."""

    count, lengths = read_fasta_lengths(path)

    invalid_lengths = sorted(set(lengths) - {expected_length})

    if invalid_lengths:
        raise ValueError(
            "{} contains sequence lengths {}, expected only {} bp.".format(
                path.name, invalid_lengths, expected_length
            )
        )

    return {
        "sample_id": path.stem,
        "records": count,
        "sequence_length": expected_length,
        "file_size_bytes": path.stat().st_size,
        "sha256": sha256_file(path)
    }


def get_package_version(package_name):
    try:
        return importlib_metadata.version(package_name)
    except importlib_metadata.PackageNotFoundError:
        return "unknown"


def validate_outputs(output_dir, expected_sample_ids):
    """Validate BIOM outputs, reference partitions, and per-sample counts."""

    required_files = [
        "all.biom",
        "all.seqs.fa",
        "reference-hit.biom",
        "reference-hit.seqs.fa",
        "reference-non-hit.biom",
        "reference-non-hit.seqs.fa"
    ]

    missing = [
        filename for filename in required_files
        if not (output_dir / filename).is_file()
    ]

    if missing:
        raise RuntimeError(
            "Deblur did not produce all expected files: {}".format(missing)
        )

    all_table = load_table(str(output_dir / "all.biom"))
    hit_table = load_table(str(output_dir / "reference-hit.biom"))
    nonhit_table = load_table(
        str(output_dir / "reference-non-hit.biom")
    )

    all_ids = set(all_table.ids(axis="observation"))
    hit_ids = set(hit_table.ids(axis="observation"))
    nonhit_ids = set(nonhit_table.ids(axis="observation"))

    all_samples = set(all_table.ids(axis="sample"))
    hit_samples = set(hit_table.ids(axis="sample"))
    nonhit_samples = set(nonhit_table.ids(axis="sample"))

    expected_samples = set(expected_sample_ids)

    if all_samples != expected_samples:
        raise RuntimeError(
            "Sample IDs in all.biom do not match the input FASTA files."
        )

    if hit_samples != expected_samples:
        raise RuntimeError(
            "Sample IDs in reference-hit.biom do not match."
        )

    if not nonhit_samples.issubset(expected_samples):
        raise RuntimeError(
            "reference-non-hit.biom contains unexpected sample IDs."
        )

    overlap = hit_ids & nonhit_ids
    missing_features = all_ids - (hit_ids | nonhit_ids)
    unexpected_features = (hit_ids | nonhit_ids) - all_ids

    if overlap or missing_features or unexpected_features:
        raise RuntimeError(
            "Reference partition validation failed: "
            "overlap={}, missing={}, unexpected={}".format(
                len(overlap),
                len(missing_features),
                len(unexpected_features)
            )
        )

    per_sample_count_valid = True

    for sample_id in sorted(expected_samples):
        all_sample_count = float(
            all_table.data(sample_id, axis="sample").sum()
        )
        hit_sample_count = float(
            hit_table.data(sample_id, axis="sample").sum()
        )

        if sample_id in nonhit_samples:
            nonhit_sample_count = float(
                nonhit_table.data(sample_id, axis="sample").sum()
            )
        else:
            nonhit_sample_count = 0.0

        if abs(
            all_sample_count -
            (hit_sample_count + nonhit_sample_count)
        ) > 1e-6:
            per_sample_count_valid = False
            raise RuntimeError(
                "Per-sample count mismatch for {}: "
                "all={}, hit={}, non-hit={}".format(
                    sample_id,
                    all_sample_count,
                    hit_sample_count,
                    nonhit_sample_count
                )
            )

    all_count = float(all_table.sum())
    hit_count = float(hit_table.sum())
    nonhit_count = float(nonhit_table.sum())

    if abs(all_count - (hit_count + nonhit_count)) > 1e-6:
        raise RuntimeError("BIOM count totals do not reconcile.")

    return {
        "samples": len(all_samples),
        "nonhit_samples": len(nonhit_samples),
        "samples_without_nonhit_reads": len(
            expected_samples - nonhit_samples
        ),
        "all_features": len(all_ids),
        "hit_features": len(hit_ids),
        "nonhit_features": len(nonhit_ids),
        "all_counts": all_count,
        "hit_counts": hit_count,
        "nonhit_counts": nonhit_count,
        "partition_overlap": len(overlap),
        "partition_missing": len(missing_features),
        "partition_unexpected": len(unexpected_features),
        "partition_valid": True,
        "per_sample_count_valid": per_sample_count_valid
    }



def export_downstream_outputs(output_dir, base, expected_sample_ids):
    """
    Export a downstream-compatible feature table and processing statistics.
    """

    all_table = load_table(str(output_dir / "all.biom"))
    hit_table = load_table(str(output_dir / "reference-hit.biom"))
    nonhit_table = load_table(
        str(output_dir / "reference-non-hit.biom")
    )

    sample_ids = list(all_table.ids(axis="sample"))
    feature_ids = list(all_table.ids(axis="observation"))

    if set(sample_ids) != set(expected_sample_ids):
        raise RuntimeError(
            "Cannot export: BIOM sample IDs do not match expected IDs."
        )

    # BIOM observation rows and sample columns.
    dataframe = all_table.to_dataframe(dense=True)

    feature_table_path = output_dir / "feature_table.tsv"

    with feature_table_path.open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["feature_id"] + sample_ids)

        for feature_id in feature_ids:
            values = []

            for sample_id in sample_ids:
                value = float(dataframe.loc[feature_id, sample_id])

                if (
                    not math.isfinite(value)
                    or value < 0
                    or not value.is_integer()
                ):
                    raise RuntimeError(
                        "Invalid count for feature {} and sample {}: {}"
                        .format(feature_id, sample_id, value)
                    )

                values.append(int(value))

            writer.writerow([feature_id] + values)

    # Read preparation statistics.
    preparation_path = base / "preparation_stats.json"

    if not preparation_path.is_file():
        raise FileNotFoundError(
            "Preparation statistics are missing: {}".format(
                preparation_path
            )
        )

    preparation_records = json.loads(
        preparation_path.read_text(encoding="utf-8")
    )

    preparation_by_sample = {}

    for record in preparation_records:
        sample_id = record["sample_id"]

        if sample_id in preparation_by_sample:
            raise RuntimeError(
                "Duplicate preparation-statistics sample: {}".format(
                    sample_id
                )
            )

        preparation_by_sample[sample_id] = record

    if set(preparation_by_sample) != set(expected_sample_ids):
        raise RuntimeError(
            "Preparation-statistics sample IDs do not match "
            "the selected Deblur samples."
        )

    nonhit_sample_ids = set(nonhit_table.ids(axis="sample"))

    def sample_counts(table, sample_id):
        values = table.data(sample_id, axis="sample")
        total = float(values.sum())
        feature_count = int((values > 0).sum())

        if not math.isfinite(total) or total < 0 or not total.is_integer():
            raise RuntimeError(
                "Invalid sample count for {}: {}".format(
                    sample_id, total
                )
            )

        return int(total), feature_count

    stats_path = output_dir / "processing_stats.tsv"

    columns = [
        "sample_id",
        "mode",
        "input_R1_reads",
        "prepared_reads",
        "length_counts",
        "retained_reads",
        "retained_features",
        "reference_hit_reads",
        "reference_non_hit_reads",
        "retention_fraction"
    ]

    with stats_path.open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t"
        )
        writer.writeheader()

        for sample_id in sample_ids:
            preparation = preparation_by_sample[sample_id]

            retained_reads, retained_features = sample_counts(
                all_table, sample_id
            )
            hit_reads, _ = sample_counts(hit_table, sample_id)

            if sample_id in nonhit_sample_ids:
                nonhit_reads, _ = sample_counts(
                    nonhit_table, sample_id
                )
            else:
                nonhit_reads = 0

            prepared_reads = int(preparation["prepared_reads"])

            if prepared_reads < 0:
                raise RuntimeError(
                    "Negative prepared read count for {}".format(sample_id)
                )

            retention_fraction = (
                retained_reads / prepared_reads
                if prepared_reads > 0
                else ""
            )

            writer.writerow({
                "sample_id": sample_id,
                "mode": preparation["mode"],
                "input_R1_reads": preparation["input_R1_reads"],
                "prepared_reads": prepared_reads,
                "length_counts": json.dumps(
                    preparation["length_counts"],
                    sort_keys=True
                ),
                "retained_reads": retained_reads,
                "retained_features": retained_features,
                "reference_hit_reads": hit_reads,
                "reference_non_hit_reads": nonhit_reads,
                "retention_fraction": retention_fraction
            })

    return {
        "feature_table": feature_table_path,
        "processing_stats": stats_path
    }


def main():
    parser = argparse.ArgumentParser(
        description="Safe and reproducible Deblur workflow."
    )

    parser.add_argument("--config", required=True)

    parser.add_argument(
        "--dataset",
        choices=["cohort_70", "mock12"],
        required=True
    )

    parser.add_argument(
        "--mode",
        choices=["forward", "merged"],
        default=None
    )

    parser.add_argument(
        "--trim-length",
        type=int,
        required=True
    )

    run_type = parser.add_mutually_exclusive_group(required=True)

    run_type.add_argument(
        "--pilot",
        action="store_true",
        help="Run a limited, deterministic pilot."
    )

    run_type.add_argument(
        "--full-cohort",
        action="store_true",
        help="Run all staged samples after confirming their count."
    )

    parser.add_argument(
        "--pilot-samples",
        type=int,
        default=3
    )

    parser.add_argument(
        "--expected-samples",
        type=int,
        default=None
    )

    args = parser.parse_args()

    if args.trim_length <= 0:
        raise ValueError("Trim length must be positive.")

    if args.pilot_samples <= 0:
        raise ValueError("Pilot sample count must be positive.")

    if args.full_cohort and args.expected_samples is None:
        raise ValueError(
            "Full-cohort mode requires --expected-samples."
        )

    if (
        args.expected_samples is not None
        and args.expected_samples <= 0
    ):
        raise ValueError("Expected sample count must be positive.")

    config_path = Path(args.config).resolve()

    if not config_path.is_file():
        raise FileNotFoundError(
            "Configuration file not found: {}".format(config_path)
        )

    config = yaml.safe_load(
        config_path.read_text(encoding="utf-8")
    )

    root = (
        config_path.parent /
        config.get("project_root", "..")
    ).resolve()

    deblur_config = config["deblur"]

    mode = args.mode or deblur_config.get(
        "default_mode", "forward"
    )

    base = (
        root /
        config["outputs"]["root"] /
        "deblur" /
        args.dataset /
        mode
    ).resolve()

    staging = base / "staging"

    if not staging.is_dir():
        raise FileNotFoundError(
            "Staging directory not found: {}".format(staging)
        )

    fasta_files = sorted(staging.glob("*.fasta"))

    if not fasta_files:
        raise FileNotFoundError(
            "No .fasta files found in {}".format(staging)
        )

    # Select samples deterministically.
    if args.pilot:
        if len(fasta_files) < args.pilot_samples:
            raise ValueError(
                "Requested {} pilot samples, but only {} FASTA files exist."
                .format(args.pilot_samples, len(fasta_files))
            )

        selected_files = fasta_files[:args.pilot_samples]
        run_label = "pilot"

    else:
        if len(fasta_files) != args.expected_samples:
            raise ValueError(
                "Full-cohort safety check failed: expected {} FASTA files, "
                "but found {}. No Deblur run was started.".format(
                    args.expected_samples, len(fasta_files)
                )
            )

        selected_files = fasta_files
        run_label = "full_cohort"

    sample_ids = [path.stem for path in selected_files]

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("Duplicate sample IDs detected.")

    # Validate all input FASTA files before starting Deblur.
    input_manifest = []

    for fasta in selected_files:
        input_manifest.append(
            validate_fasta(fasta, args.trim_length)
        )

    exe = shutil.which(
        deblur_config.get("executable", "deblur")
    )

    if not exe:
        raise RuntimeError(
            "Deblur executable not found. Activate deblurenv first."
        )

    # Verify the installed CLI supports the required arguments.
    help_run = subprocess.run(
        [exe, "workflow", "--help"],
        capture_output=True,
        text=True
    )

    help_text = help_run.stdout + help_run.stderr

    required_options = [
        "--seqs-fp",
        "--output-dir",
        "--trim-length",
        "--jobs-to-start",
        "--threads-per-sample",
        "--mean-error",
        "--indel-prob",
        "--indel-max",
        "--log-file"
    ]

    missing_options = [
        option for option in required_options
        if option not in help_text
    ]

    if missing_options:
        raise RuntimeError(
            "Installed Deblur CLI is missing expected options: {}".format(
                missing_options
            )
        )

    jobs = int(
        deblur_config.get(
            "jobs_to_start",
            deblur_config.get("threads", 4)
        )
    )

    threads_per_sample = int(
        deblur_config.get("threads_per_sample", 1)
    )

    if jobs <= 0 or threads_per_sample <= 0:
        raise ValueError("Deblur job/thread counts must be positive.")

    # Create a unique run directory. Never reuse an existing directory.
    timestamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    run_id = "{}_{}_{}_{}".format(
        args.dataset, mode, run_label, timestamp
    )

    runs_root = base / "runs"
    runs_root.mkdir(parents=True, exist_ok=True)

    run_dir = runs_root / run_id
    run_dir.mkdir(exist_ok=False)

    # Deblur must receive a fresh output directory that does not exist yet.
    output_dir = run_dir / "deblur_output"

    # Create a separate input directory containing symlinks.
    # This avoids copying or modifying the original FASTA files.
    selected_input_dir = run_dir / "input_fasta"
    selected_input_dir.mkdir()

    for fasta in selected_files:
        link = selected_input_dir / fasta.name
        link.symlink_to(fasta.resolve())

    deblur_log = run_dir / "deblur.log"
    console_log = run_dir / "console.log"

    d = deblur_config

    command = [
        exe,
        "workflow",
        "--seqs-fp", str(selected_input_dir),
        "--output-dir", str(output_dir),
        "--trim-length", str(args.trim_length),
        "--jobs-to-start", str(jobs),
        "--threads-per-sample", str(threads_per_sample),
        "--min-reads", str(d.get("min_reads", 10)),
        "--min-size", str(d.get("min_size", 2)),
        "--mean-error", str(d.get("mean_error", 0.005)),
        "--indel-prob", str(d.get("indel_prob", 0.01)),
        "--indel-max", str(d.get("indel_max", 3)),
        "--log-file", str(deblur_log)
    ]

    try:
        deblur_version = get_package_version("deblur")
    except Exception:
        deblur_version = "unknown"

    run_info = {
        "run_id": run_id,
        "status": "RUNNING",
        "started_at_utc": utc_now(),
        "dataset": args.dataset,
        "mode": mode,
        "run_type": run_label,
        "sample_count": len(selected_files),
        "sample_ids": sample_ids,
        "trim_length": args.trim_length,
        "input_fasta": input_manifest,
        "parameters": {
            "jobs_to_start": jobs,
            "threads_per_sample": threads_per_sample,
            "min_reads": int(d.get("min_reads", 10)),
            "min_size": int(d.get("min_size", 2)),
            "mean_error": float(d.get("mean_error", 0.005)),
            "indel_prob": float(d.get("indel_prob", 0.01)),
            "indel_max": int(d.get("indel_max", 3))
        },
        "software": {
            "deblur": deblur_version,
            "python": sys.version
        },
        "command": command,
        "command_shell": shlex.join(command),
        "input_directory": str(selected_input_dir),
        "output_directory": str(output_dir),
        "deblur_log": str(deblur_log),
        "console_log": str(console_log)
    }

    info_path = run_dir / "run_info.json"
    write_json(info_path, run_info)

    print("Starting Deblur.")
    print("Run ID:", run_id)
    print("Samples:", len(selected_files))
    print("Trim length:", args.trim_length)
    print("Output:", output_dir)

    try:
        with console_log.open("w", encoding="utf-8") as log:
            result = subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False
            )

        run_info["return_code"] = result.returncode

        if result.returncode != 0:
            raise RuntimeError(
                "Deblur returned exit code {}. Inspect the logs.".format(
                    result.returncode
                )
            )

        validation = validate_outputs(output_dir, sample_ids)

        run_info["validation"] = validation

        exported = export_downstream_outputs(
            output_dir,
            base,
            sample_ids
        )

        run_info["method"] = "Deblur"
        run_info["feature_type"] = "Deblur_ESV"
        run_info["feature_type_note"] = (
            "Deblur_ESV is a downstream integration convention."
        )

        run_info["output_contract_version"] = "1.0"
        run_info["outputs"] = {}

        output_files = [
            output_dir / "all.biom",
            output_dir / "all.seqs.fa",
            output_dir / "reference-hit.biom",
            output_dir / "reference-hit.seqs.fa",
            output_dir / "reference-non-hit.biom",
            output_dir / "reference-non-hit.seqs.fa",
            exported["feature_table"],
            exported["processing_stats"]
        ]

        for path in output_files:
            run_info["outputs"][path.name] = {
                "path": str(path.relative_to(run_dir)),
                "size_bytes": path.stat().st_size,
                "sha256": sha256_file(path)
            }

        run_info["status"] = "COMPLETED"
        run_info["finished_at_utc"] = utc_now()

        write_json(info_path, run_info)

        print("\nDeblur completed successfully.")
        print("Run directory:", run_dir)
        print("BIOM validation:", json.dumps(validation, indent=2))

    except Exception as error:
        run_info["status"] = "FAILED"
        run_info["error"] = str(error)
        run_info["finished_at_utc"] = utc_now()

        write_json(info_path, run_info)

        print("\nERROR:", error, file=sys.stderr)
        print("Run files preserved at:", run_dir, file=sys.stderr)

        raise


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print("ERROR:", error, file=sys.stderr)
        sys.exit(1)
