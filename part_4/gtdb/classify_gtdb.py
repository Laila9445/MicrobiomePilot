#!/usr/bin/env python3
"""GTDB r232 16S SSU BLAST+ Taxonomy Classifier (Windows & Linux native).

Fixes all 4 upstream issues documented in the Microbiome Multiverse audit:
1. Replaces hardcoded paths with CLI arguments (``--fasta``, ``--out``,
   ``--blast-out``, ``--gtdb-dir``, ``--blastn``, ``--makeblastdb``, ``--threads``,
   ``--id-map``) while retaining sensible defaults.
2. Automatically unpacks ``bac120`` + ``ar53`` GTDB r232 archives and builds the
   local BLAST nucleotide database via ``makeblastdb`` (or ``makeblastdb.exe``)
   and runs ``blastn`` (or ``blastn.exe``) when no cached BLAST table is passed.
3. Strips ``;size=...`` suffixes from both FASTA headers and BLAST ``qseqid`` so
   feature IDs match ``zotu_table.tsv`` and all count matrices 100%.
4. Splits GTDB lineage strings into standardized ``Domain``/``Kingdom``..``Species``
   columns and enforces 16S rRNA percent-identity cutoffs (``>= 98.7%`` Species,
   ``>= 94.5%`` Genus, ``>= 86.5%`` Family, ``>= 82.0%`` Order, ``>= 78.5%`` Class,
   ``>= 75.0%`` Phylum; ``>= 80%`` query coverage).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import shutil
import subprocess
from pathlib import Path

RANK_CUTOFFS = [
    ("Kingdom", "d__", 0.0),
    ("Phylum", "p__", 75.0),
    ("Class", "c__", 78.5),
    ("Order", "o__", 82.0),
    ("Family", "f__", 86.5),
    ("Genus", "g__", 94.5),
    ("Species", "s__", 98.7),
]


def find_exe(name: str, explicit: str | None = None) -> str | None:
    if explicit:
        return explicit if Path(explicit).exists() or shutil.which(explicit) else None
    for cand in (name, f"{name}.exe"):
        found = shutil.which(cand)
        if found:
            return found
    return None


def strip_feature_id(raw_id: str) -> str:
    return raw_id.strip().split()[0].split(";size=")[0].split(";")[0]


def ensure_gtdb_reference(gtdb_dir: Path, makeblastdb_exe: str | None) -> tuple[Path, Path]:
    """Ensure combined GTDB r232 taxonomy TSV and BLAST DB exist in ``gtdb_dir``."""
    tax_combined = gtdb_dir / "gtdb_taxonomy_r232.tsv"
    fna_combined = gtdb_dir / "gtdb_ssu_r232.fna"
    db_prefix = gtdb_dir / "gtdb_ssu_db"

    if not tax_combined.exists():
        sources = [gtdb_dir / "bac120_taxonomy_r232.tsv.gz", gtdb_dir / "ar53_taxonomy_r232.tsv.gz"]
        with open(tax_combined, "wt", encoding="utf-8") as out:
            for src in sources:
                if not src.exists():
                    raise FileNotFoundError(f"Missing GTDB taxonomy archive: {src}")
                with gzip.open(src, "rt", encoding="utf-8") as fh:
                    shutil.copyfileobj(fh, out)

    db_ready = any((gtdb_dir / f"gtdb_ssu_db.{ext}").exists() for ext in ("nhr", "nal", "ndb", "nin"))
    if not db_ready:
        if not fna_combined.exists():
            seq_sources = [gtdb_dir / "bac120_ssu_reps_r232.fna.gz", gtdb_dir / "ar53_ssu_reps_r232.fna.gz"]
            with open(fna_combined, "wt", encoding="utf-8") as out:
                for src in seq_sources:
                    if not src.exists():
                        raise FileNotFoundError(f"Missing GTDB SSU FASTA archive: {src}")
                    with gzip.open(src, "rt", encoding="utf-8") as fh:
                        for ln in fh:
                            if ln.startswith(">"):
                                # Keep only accession token (e.g., >RS_GCF_000005845.2) so sseqid joins taxonomy
                                out.write(">" + ln[1:].strip().split()[0].split("~")[0] + "\n")
                            else:
                                out.write(ln)
        if not makeblastdb_exe:
            raise RuntimeError("makeblastdb executable is required to build GTDB BLAST DB.")
        subprocess.run(
            [makeblastdb_exe, "-in", str(fna_combined), "-dbtype", "nucl", "-out", str(db_prefix)],
            check=True,
            stdout=subprocess.DEVNULL,
        )

    return tax_combined, db_prefix


def load_gtdb_taxonomy(tax_file: Path) -> dict[str, str]:
    tax: dict[str, str] = {}
    with open(tax_file, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t", 1)
            if len(parts) == 2:
                acc = parts[0].strip()
                tax[acc] = parts[1].strip()
    return tax


def parse_lineage(lineage: str, pident: float, qcov: float,
                  species_cutoff: float, genus_cutoff: float, min_cov: float) -> tuple[dict[str, str], str]:
    ranks = {r: "NA" for r, _, _ in RANK_CUTOFFS}
    ranks["Species_binomial"] = "NA"
    if not lineage or lineage in ("Unclassified", "Taxonomy_not_found") or qcov < min_cov:
        return ranks, "Unclassified"

    raw_tokens = [t.strip() for t in lineage.split(";")]
    prefix_map = {}
    for tok in raw_tokens:
        if "__" in tok:
            pfx, val = tok.split("__", 1)
            prefix_map[pfx + "__"] = val.strip()

    cutoffs = dict((r, c) for r, _, c in RANK_CUTOFFS)
    cutoffs["Genus"] = genus_cutoff
    cutoffs["Species"] = species_cutoff

    deepest = "Unclassified"
    for rname, pfx, _ in RANK_CUTOFFS:
        val = prefix_map.get(pfx, "")
        if val and pident >= cutoffs[rname]:
            if rname == "Species":
                ranks["Species_binomial"] = val
                g = ranks.get("Genus", "NA")
                if g != "NA" and val.startswith(g + " "):
                    ep = val[len(g) + 1:].strip()
                    ranks["Species"] = ep if ep else val
                else:
                    ranks["Species"] = val
            else:
                ranks[rname] = val
            deepest = rname
        else:
            break
    return ranks, deepest


def classify(fasta_path: Path, out_path: Path, gtdb_dir: Path,
             blast_path: Path | None = None, reuse_blast: bool = True,
             id_map_csv: Path | None = None, species_id: float = 98.7,
             genus_id: float = 94.5, min_cov: float = 80.0,
             threads: int = 4, blastn_exe: str | None = None,
             makeblastdb_exe: str | None = None) -> dict:
    blastn_bin = find_exe("blastn", blastn_exe)
    makeblastdb_bin = find_exe("makeblastdb", makeblastdb_exe)

    if blast_path is None:
        blast_path = out_path.with_suffix(".blast.tsv")

    need_blast = not (reuse_blast and blast_path.exists() and blast_path.stat().st_size > 0)
    tax_file, db_prefix = ensure_gtdb_reference(gtdb_dir, makeblastdb_bin if need_blast else None)

    if need_blast:
        if not blastn_bin:
            raise RuntimeError("blastn executable not found and no cached BLAST output available.")
        blast_path.parent.mkdir(parents=True, exist_ok=True)
        cmd = [
            blastn_bin,
            "-query", str(fasta_path),
            "-db", str(db_prefix),
            "-out", str(blast_path),
            "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore",
            "-max_target_seqs", "10",
            "-evalue", "1e-20",
            "-num_threads", str(threads),
        ]
        subprocess.run(cmd, check=True)

    alias_to_feature: dict[str, str] = {}
    if id_map_csv and id_map_csv.exists():
        with open(id_map_csv, "r", encoding="utf-8") as mf:
            for row in csv.DictReader(mf):
                alias_to_feature[row["alias_id"].strip()] = row["feature_id"].strip()

    queries: list[str] = []
    seen_q: set[str] = set()
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                qid = strip_feature_id(ln[1:])
                if qid not in seen_q:
                    seen_q.add(qid)
                    queries.append(qid)

    best_hits: dict[str, dict] = {}
    with open(blast_path, "r", encoding="utf-8") as fh:
        for ln in fh:
            p = ln.rstrip("\r\n").split("\t")
            if len(p) != 7:
                continue
            raw_q, ref, identity, length, qlen, evalue, bitscore = p
            query = strip_feature_id(raw_q)
            ref_acc = ref.strip().split("~")[0]
            qlen_f = float(qlen)
            cov = (float(length) / qlen_f * 100.0) if qlen_f > 0 else 0.0
            hit = {
                "ref": ref_acc,
                "identity": float(identity),
                "coverage": cov,
                "evalue": evalue,
                "bitscore": float(bitscore),
            }
            cur = best_hits.get(query)
            if cur is None or (hit["bitscore"], hit["identity"], hit["coverage"]) > (
                cur["bitscore"], cur["identity"], cur["coverage"]
            ):
                best_hits[query] = hit

    taxonomy = load_gtdb_taxonomy(tax_file)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    cols = [
        "feature_id", "Domain", "Kingdom", "Phylum", "Class", "Order", "Family",
        "Genus", "Species", "Species_binomial", "assigned_taxonomy", "resolution",
        "reference_db", "db_version", "Percent_identity", "Query_coverage",
        "E_value", "Bit_score", "GTDB_reference", "GTDB_taxonomy", "Match_status", "status",
    ]
    n_classified = n_genus = n_species = 0
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(cols)
        for q in queries:
            fid = alias_to_feature.get(q, q)
            hit = best_hits.get(q)
            if hit:
                raw_lin = taxonomy.get(hit["ref"], "Taxonomy_not_found")
                ranks, res = parse_lineage(raw_lin, hit["identity"], hit["coverage"],
                                           species_id, genus_id, min_cov)
                assigned_parts = [ranks[r] for r, _, _ in RANK_CUTOFFS if ranks[r] != "NA"]
                assigned = ";".join(assigned_parts) if assigned_parts else "NA"
                is_cls = res != "Unclassified"
                if is_cls:
                    n_classified += 1
                if ranks["Genus"] != "NA":
                    n_genus += 1
                if ranks["Species"] != "NA":
                    n_species += 1
                writer.writerow([
                    fid, ranks["Kingdom"], ranks["Kingdom"], ranks["Phylum"], ranks["Class"],
                    ranks["Order"], ranks["Family"], ranks["Genus"], ranks["Species"],
                    ranks["Species_binomial"], assigned, res, "GTDB", "r232",
                    round(hit["identity"], 3), round(hit["coverage"], 2), hit["evalue"],
                    round(hit["bitscore"], 1), hit["ref"], raw_lin,
                    "Matched" if is_cls else "Low_confidence",
                    "classified" if is_cls else "unclassified",
                ])
            else:
                writer.writerow([
                    fid, "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",
                    "NA", "Unclassified", "GTDB", "r232", "NA", "NA", "NA", "NA",
                    "NA", "Unclassified", "No_match", "unclassified",
                ])

    total = len(queries)
    return {
        "total_features": total,
        "blast_matched": len([q for q in queries if q in best_hits]),
        "classified_kingdom": n_classified,
        "classified_genus": n_genus,
        "classified_species": n_species,
        "pct_genus": round(100.0 * n_genus / max(total, 1), 2),
        "pct_species": round(100.0 * n_species / max(total, 1), 2),
        "reused_blast": not need_blast,
    }


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="GTDB r232 16S SSU BLAST+ classifier.")
    ap.add_argument("--fasta", default=str(here.parent / "results" / "pilot" / "zotus_no_chimeras.fasta"))
    ap.add_argument("--out", default=str(here / "zotu_gtdb_taxonomy.tsv"))
    ap.add_argument("--blast-out", default=None)
    ap.add_argument("--gtdb-dir", default=str(here))
    ap.add_argument("--id-map", default=None, help="Optional CSV mapping alias_id -> feature_id")
    ap.add_argument("--species-id", type=float, default=98.7)
    ap.add_argument("--genus-id", type=float, default=94.5)
    ap.add_argument("--min-cov", type=float, default=80.0)
    ap.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 1))
    ap.add_argument("--blastn", default=None)
    ap.add_argument("--makeblastdb", default=None)
    ap.add_argument("--force-blast", action="store_true")
    args = ap.parse_args()

    blast_out = Path(args.blast_out) if args.blast_out else (
        here / "zotu_gtdb_blast.tsv"
        if Path(args.out).resolve() == (here / "zotu_gtdb_taxonomy.tsv").resolve()
        else Path(args.out).with_suffix(".blast.tsv")
    )
    stats = classify(
        fasta_path=Path(args.fasta),
        out_path=Path(args.out),
        gtdb_dir=Path(args.gtdb_dir),
        blast_path=blast_out,
        reuse_blast=not args.force_blast,
        id_map_csv=Path(args.id_map) if args.id_map else None,
        species_id=args.species_id,
        genus_id=args.genus_id,
        min_cov=args.min_cov,
        threads=args.threads,
        blastn_exe=args.blastn,
        makeblastdb_exe=args.makeblastdb,
    )
    print("DONE:", stats)


if __name__ == "__main__":
    main()
