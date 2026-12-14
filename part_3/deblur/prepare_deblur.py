import argparse
import csv
import gzip
import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path
import sys
import yaml

def resolve(root, value):
    p = Path(str(value))
    return p if p.is_absolute() else (root / p).resolve()

def open_text(path):
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path, "rt")

def fastq_records(path):
    with open_text(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s, plus, q = fh.readline(), fh.readline(), fh.readline()
            if not (s and plus and q):
                raise ValueError(f"Truncated FASTQ record in {path}")
            h, s, plus, q = h.rstrip(), s.rstrip(), plus.rstrip(), q.rstrip()
            if not h.startswith("@") or not plus.startswith("+") or len(s) != len(q):
                raise ValueError(f"Invalid FASTQ record in {path}: {h[:80]}")
            yield h, s, q

def manifest_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise ValueError("Manifest has no header")
        fields = {x.strip().lower(): x for x in reader.fieldnames}
        def choose(*names):
            for n in names:
                if n.lower() in fields:
                    return fields[n.lower()]
            raise ValueError(f"Manifest missing required column; expected one of {names}. Found {reader.fieldnames}")
        sid_col = choose("sample_id")
        f_col = choose("forward_path_or_URL", "forward_path", "r1_path", "r1")
        r_col = choose("reverse_path_or_URL", "reverse_path", "r2_path", "r2")
        for row in reader:
            sid = (row.get(sid_col) or "").strip()
            if not sid:
                continue
            yield sid, (row.get(f_col) or "").strip(), (row.get(r_col) or "").strip()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--dataset", choices=["cohort_70", "mock12"], required=True)
    ap.add_argument("--mode", choices=["forward", "merged"], default=None)
    ap.add_argument("--limit", type=int, default=0, help="Process only first N samples for pilot")
    args = ap.parse_args()

    cfg_path = Path(args.config).resolve()
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    root = (cfg_path.parent / cfg.get("project_root", "..")).resolve()
    mode = args.mode or cfg["deblur"].get("default_mode", "forward")
    manifest_value = cfg["inputs"]["manifest"] if args.dataset == "cohort_70" else cfg["inputs"]["mock_manifest"]
    manifest = resolve(root, manifest_value)
    if not manifest.is_file():
        raise FileNotFoundError(f"Manifest not found: {manifest}")
    vsearch = shutil.which(cfg["deblur"].get("vsearch_executable", "vsearch"))
    if mode == "merged" and not vsearch:
        raise RuntimeError("VSEARCH is required for merged mode but was not found on PATH.")

    out_root = resolve(root, cfg["outputs"]["root"]) / "deblur" / args.dataset / mode
    staging = out_root / "staging"
    staging.mkdir(parents=True, exist_ok=True)
    stats = []
    seen = set()
    rows = list(manifest_rows(manifest))
    if args.limit:
        rows = rows[:args.limit]
    if not rows:
        raise ValueError("No samples found in manifest.")

    for sid, r1_raw, r2_raw in rows:
        if sid in seen:
            raise ValueError(f"Duplicate sample_id in manifest: {sid}")
        seen.add(sid)
        r1 = resolve(root, r1_raw)
        r2 = resolve(root, r2_raw) if r2_raw else None
        if not r1.is_file() or r1.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty R1 for {sid}: {r1}")
        if mode == "merged" and (r2 is None or not r2.is_file() or r2.stat().st_size == 0):
            raise FileNotFoundError(f"Missing/empty R2 for merged sample {sid}: {r2}")

        out_fa = staging / f"{sid}.fasta"
        n_in = n_out = 0
        lengths = Counter()
        if mode == "forward":
            with out_fa.open("w", encoding="ascii", newline="\n") as out:
                for i, (_, seq, _) in enumerate(fastq_records(r1), 1):
                    n_in += 1
                    lengths[len(seq)] += 1
                    out.write(f">{sid}_{i}\n{seq.upper()}\n")
                    n_out += 1
        else:
            merged_fastq = staging / f"{sid}.merged.fastq"
            cmd = [vsearch, "--fastq_mergepairs", str(r1), "--reverse", str(r2),
                   "--fastqout", str(merged_fastq), "--threads",
                   str(cfg["deblur"].get("threads", 4))]
            log = staging / f"{sid}.vsearch.log"
            with log.open("w", encoding="utf-8") as lf:
                subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, check=True)
            with out_fa.open("w", encoding="ascii", newline="\n") as out:
                for i, (_, seq, _) in enumerate(fastq_records(merged_fastq), 1):
                    n_out += 1
                    lengths[len(seq)] += 1
                    out.write(f">{sid}_{i}\n{seq.upper()}\n")
            # R1 count is recorded separately; exact pairing is checked by VSEARCH.
            n_in = sum(1 for _ in fastq_records(r1))
        stats.append({"sample_id": sid, "mode": mode, "input_R1_reads": n_in,
                      "prepared_reads": n_out, "length_counts": dict(lengths),
                      "staging_fasta": str(out_fa)})
        if n_out == 0:
            raise RuntimeError(f"No prepared sequences for {sid}; inspect VSEARCH log or input FASTQ.")

    (out_root / "preparation_stats.json").write_text(json.dumps(stats, indent=2), encoding="utf-8")
    (out_root / "run_info.json").write_text(json.dumps({
        "method": "Deblur input preparation", "dataset": args.dataset, "mode": mode,
        "sample_count": len(stats), "pilot_limit": args.limit or None,
        "manifest": str(manifest), "vsearch": vsearch if mode == "merged" else None,
        "status": "PREPARED_NOT_DENOISED"
    }, indent=2), encoding="utf-8")
    print(f"Prepared {len(stats)} samples in {staging}")
    print("Inspect preparation_stats.json and choose a trim length before running Deblur.")

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
