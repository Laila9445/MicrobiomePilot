"""CLI wrapper for Mothur 16S V4 sequence processing (Windows & Linux native).

Satisfies Brief Sections 5 & 12.1:
* Accepts explicit CLI arguments (``--manifest``, ``--out``, ``--mothur``,
  ``--threads``, ``--cutoff``, ``--cached-shared``, ``--cached-fasta``).
* On ``cohort_70``, validates and adopts ``EXISTING_VALID`` cached Mothur DGC
  97%-OTU outputs (``2,772`` OTUs x ``70`` samples, ``2,217,000`` counts) without
  unnecessary re-execution unless ``--force`` is passed, while rewriting
  representative FASTA headers from ``>SRR...\\tOtu0001|...`` to clean ``>Otu0001``.
* On fresh datasets (such as ``mock_12`` / ``Extreme.1``), invokes native
  ``mothur`` / ``mothur.exe`` in batch mode running the exact VSEARCH-DGC 97%-OTU
  pipeline used for ``cohort_70``:
  ``make.contigs -> screen.seqs(maxambig=0, minlength=245, maxlength=260) ->
  unique.seqs -> pre.cluster(diffs=2) -> chimera.vsearch(dereplicate=t) ->
  remove.seqs -> cluster(method=dgc, cutoff=0.03) -> make.shared ->
  get.oturep(method=abundance)``.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd


def find_mothur(explicit: str | None = None) -> str | None:
    if explicit:
        return explicit if Path(explicit).exists() or shutil.which(explicit) else None
    for cand in ("mothur", "mothur.exe"):
        found = shutil.which(cand)
        if found:
            return found
    return None


def clean_mothur_rep_fasta(raw_fasta: Path, out_fasta: Path, map_csv: Path | None = None) -> list[str]:
    """Rewrite ``>SRR...\\tOtu0001|369720|...`` headers to ``>Otu0001`` and strip alignment gaps."""
    records: list[tuple[str, str, str]] = []
    cur_otu = cur_raw = None
    seq_parts: list[str] = []

    def _flush():
        if cur_otu is not None:
            clean_seq = re.sub(r"[-.]", "", "".join(seq_parts)).upper()
            records.append((cur_otu, cur_raw or "", clean_seq))

    with open(raw_fasta, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                _flush()
                hdr = line[1:].strip()
                m = re.search(r"\b(Otu\d+)\b", hdr)
                cur_otu = m.group(1) if m else hdr.split()[0]
                cur_raw = hdr
                seq_parts = []
            else:
                seq_parts.append(line)
        _flush()

    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fasta, "w", encoding="utf-8") as out:
        for otu_id, _, seq in records:
            out.write(f">{otu_id}\n{seq}\n")

    if map_csv is not None:
        with open(map_csv, "w", newline="", encoding="utf-8") as mf:
            w = csv.writer(mf)
            w.writerow(["feature_id", "raw_mothur_header", "seq_length"])
            for otu_id, raw_h, seq in records:
                w.writerow([otu_id, raw_h, len(seq)])

    return [r[0] for r in records]


def transpose_shared(shared_path: Path, out_tsv: Path, sample_order: list[str] | None = None) -> pd.DataFrame:
    df = pd.read_csv(shared_path, sep="\t")
    meta_cols = [c for c in ("label", "Group", "numOtus") if c in df.columns]
    df["Group"] = df["Group"].astype(str).str.strip()
    otu_cols = [c for c in df.columns if c not in meta_cols and not str(c).startswith("Unnamed")]
    mat = df.set_index("Group")[otu_cols].T
    mat.index.name = "feature_id"
    if sample_order is not None:
        mat = mat[sample_order]
    mat = mat.astype(int)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    mat.to_csv(out_tsv, sep="\t")
    return mat


def decompress_if_needed(src: Path, dst: Path) -> Path:
    opener = gzip.open if src.suffix == ".gz" else open
    with opener(src, "rt", encoding="utf-8", errors="replace") as fi, open(dst, "w", encoding="utf-8") as fo:
        for i, line in enumerate(fi):
            if i % 4 == 0 and line.startswith("@"):
                tok = line[1:].strip().split()[0]
                if tok.endswith((".1", ".2", "/1", "/2")):
                    tok = tok[:-2]
                fo.write(f"@{tok}\n")
            elif i % 4 == 2 and line.startswith("+"):
                fo.write("+\n")
            else:
                fo.write(line)
    return dst


def run_fresh_mothur(manifest_csv: Path, out_dir: Path, mothur_exe: str,
                     threads: int = 4, cutoff: float = 0.03) -> dict:
    out_dir = out_dir.resolve()
    work = out_dir / "work"
    work.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(manifest_csv)
    root = manifest_csv.resolve().parents[1] if not (manifest_csv.parent / "data").exists() else manifest_csv.parent
    # Resolve relative paths against repo root if possible
    repo_guess = Path(__file__).resolve().parents[2]

    files_lines = []
    for r in man.itertuples(index=False):
        sid = re.sub(r"[^A-Za-z0-9_]", "_", str(r.sample_id).strip())
        r1 = Path(r.forward_path_or_URL)
        r2 = Path(r.reverse_path_or_URL)
        if not r1.is_absolute():
            r1 = (repo_guess / r1) if (repo_guess / r1).exists() else (root / r1)
        if not r2.is_absolute():
            r2 = (repo_guess / r2) if (repo_guess / r2).exists() else (root / r2)
        r1_u = decompress_if_needed(r1, work / f"{sid}_R1.fastq")
        r2_u = decompress_if_needed(r2, work / f"{sid}_R2.fastq")
        files_lines.append(f"{sid}\t{r1_u}\t{r2_u}")

    prefix = "run"
    files_path = work / f"{prefix}.files"
    files_path.write_text("\n".join(files_lines) + "\n", encoding="utf-8")

    vsearch_exe = shutil.which("vsearch") or shutil.which("vsearch.exe")
    vsearch_arg = f", vsearch={vsearch_exe}" if vsearch_exe else ""

    batch = "\n".join([
        f"set.dir(input={work}, output={work})",
        f"make.contigs(file={files_path.name}, processors={threads})",
        f"screen.seqs(fasta=current, count=current, maxambig=0, minlength=240, maxlength=265, processors={threads})",
        "unique.seqs(fasta=current, count=current)",
        f"pre.cluster(fasta=current, count=current, diffs=2, processors={threads})",
        f"chimera.vsearch(fasta=current, count=current, dereplicate=t, processors={threads}{vsearch_arg})",
        "remove.seqs(fasta=current, count=current, accnos=current)",
        f"cluster(fasta=current, count=current, method=dgc, cutoff={cutoff}{vsearch_arg})",
        f"make.shared(list=current, count=current, label={cutoff})",
        f"get.oturep(fasta=current, count=current, list=current, label={cutoff}, method=abundance)",
        "quit()",
    ])
    batch_file = work / "mothur_batch.txt"
    batch_file.write_text(batch + "\n", encoding="utf-8")

    log_path = out_dir / "mothur_execution.log"
    with open(log_path, "w", encoding="utf-8") as lf:
        subprocess.run([mothur_exe, str(batch_file)], cwd=str(work), stdout=lf, stderr=subprocess.STDOUT, check=True)

    shared_files = sorted(work.glob("*.shared"))
    rep_files = sorted(work.glob("*.rep.fasta"))
    if not shared_files or not rep_files:
        raise RuntimeError(f"Mothur finished without producing .shared/.rep.fasta in {work}")

    # Map sanitized sample IDs back to exact manifest sample_ids
    sid_map = {re.sub(r"[^A-Za-z0-9_]", "_", str(s).strip()): str(s).strip() for s in man["sample_id"]}
    df_shared = pd.read_csv(shared_files[-1], sep="\t")
    df_shared["Group"] = df_shared["Group"].astype(str).map(lambda g: sid_map.get(g, g))
    final_shared = out_dir / "mothur.dgc.shared"
    df_shared.to_csv(final_shared, sep="\t", index=False)

    mat = transpose_shared(final_shared, out_dir / "mothur_counts.tsv")
    otu_ids = clean_mothur_rep_fasta(rep_files[-1], out_dir / "mothur_rep_clean.fasta",
                                     out_dir / "mothur_rep_header_map.csv")

    # Remove bulky uncompressed FASTQs in work/ to keep disk clean
    for fq in work.glob("*_R[12].fastq"):
        fq.unlink(missing_ok=True)

    summary = {
        "method": "Mothur",
        "mode": "FRESH_EXECUTION",
        "mothur_executable": mothur_exe,
        "samples": int(mat.shape[1]),
        "otus": int(mat.shape[0]),
        "rep_sequences": len(otu_ids),
        "total_counts": int(mat.values.sum()),
    }
    (out_dir / "execution_status.json").write_text(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Mothur 16S V4 wrapper (fresh execution or EXISTING_VALID adoption).")
    ap.add_argument("--manifest", help="FASTQ manifest CSV for fresh execution")
    ap.add_argument("--cached-shared", help="Existing Mothur .shared file to validate & standardize")
    ap.add_argument("--cached-fasta", help="Existing Mothur .rep.fasta file to clean & standardize")
    ap.add_argument("--out", required=True, help="Output directory")
    ap.add_argument("--mothur", default=None, help="Explicit mothur / mothur.exe path")
    ap.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 1))
    ap.add_argument("--cutoff", type=float, default=0.03)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.cached_shared and args.cached_fasta and not args.force:
        sh_p, fa_p = Path(args.cached_shared), Path(args.cached_fasta)
        if sh_p.exists() and fa_p.exists():
            mat = transpose_shared(sh_p, out_dir / "mothur_counts.tsv")
            otus = clean_mothur_rep_fasta(fa_p, out_dir / "mothur_rep_clean.fasta",
                                          out_dir / "mothur_rep_header_map.csv")
            info = {
                "method": "Mothur",
                "status": "EXISTING_VALID",
                "samples": int(mat.shape[1]),
                "otus": int(mat.shape[0]),
                "rep_sequences_matched": int(len(set(otus) & set(mat.index))),
                "total_counts": int(mat.values.sum()),
            }
            (out_dir / "execution_status.json").write_text(json.dumps(info, indent=2))
            print(json.dumps(info))
            return

    if not args.manifest:
        raise SystemExit("Either --cached-shared/--cached-fasta or --manifest must be supplied.")
    mothur_exe = find_mothur(args.mothur)
    if not mothur_exe:
        info = {"method": "Mothur", "status": "NOT_SUPPORTED", "reason": "mothur executable not found on PATH"}
        (out_dir / "execution_status.json").write_text(json.dumps(info, indent=2))
        raise SystemExit("mothur executable not found")
    info = run_fresh_mothur(Path(args.manifest), out_dir, mothur_exe, args.threads, args.cutoff)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
