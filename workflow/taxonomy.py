"""Taxonomy Classification Adapters (SILVA v138.2 & GTDB r232) & Genus Aggregator.

Completes all ``4 x 2 = 8`` ``cohort_70`` taxonomy tables plus ``mock_12``
taxonomy tables and ``4 x 2 = 8`` Genus-aggregated count matrices:

* **SILVA v138.2**: Calls Nada's ``part_3/silva/run_silva.R`` (``assignTaxonomy``
  ``minBoot=50`` + ``addSpecies`` exact match against Drive ``data/silva/dada2/``)
  for ``DADA2``, ``Mothur``, and ``UNOISE3`` (plus ``mock_12``), while reusing
  ``EXISTING_VALID`` ``Deblur + SILVA`` from ``outputs_deblur_full/silva/``.
* **GTDB r232**: Calls fixed ``part_4/gtdb/classify_gtdb.py`` (``blastn`` against
  ``bac120 + ar53`` SSU r232 with ``>=98.7%`` Species and ``>=94.5%`` Genus
  identity thresholds and ``;size=`` stripping), reusing Hagar's
  ``EXISTING_VALID`` ``part_4/gtdb/zotu_gtdb_blast.tsv`` for ``UNOISE3``.
* **Standardized Hierarchy & Genus Aggregation**: Produces harmonized 7-rank
  tables (with propagated ``<Ancestor>_unclassified`` clades for LEfSe / Genus
  aggregation so zero features are silently dropped) and writes 8 Genus count
  matrices under ``results/taxonomy/genus_counts/``.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from . import config
from .cache_manager import StepResult, run_cached

INVALID_TAXA = {"", "na", "n/a", "none", "null", "unclassified", "unassigned", "unknown", "uncultured"}


def _clean_rank(val) -> str | None:
    if val is None or pd.isna(val):
        return None
    s = str(val).strip()
    if s.lower() in INVALID_TAXA or s.endswith("__"):
        return None
    return s


def standardize_taxonomy_df(df: pd.DataFrame, count_ids: list[str],
                            db_name: str, db_ver: str) -> pd.DataFrame:
    """Ensure 1-to-1 coverage of ``count_ids``, standard 7 ranks, and propagated clades."""
    df = df.copy()
    id_col = "feature_id" if "feature_id" in df.columns else df.columns[0]
    df["feature_id"] = df[id_col].astype(str).str.strip().map(lambda s: s.split(";size=")[0].split(";")[0])
    if "Kingdom" not in df.columns and "Domain" in df.columns:
        df["Kingdom"] = df["Domain"]
    df = df.drop_duplicates(subset=["feature_id"]).set_index("feature_id")
    df = df.reindex(count_ids)

    out_rows = []
    for fid in count_ids:
        row = df.loc[fid] if fid in df.index else pd.Series(dtype=object)
        clean_ranks: dict[str, str | None] = {}
        for r in config.RANKS:
            clean_ranks[r] = _clean_rank(row.get(r)) if r in df.columns else None

        # Determine deepest classified rank
        deepest = "Unclassified"
        for r in config.RANKS:
            if clean_ranks[r] is not None:
                deepest = r

        # Build propagated Kingdom..Genus labels (Check B09: e.g. Lachnospiraceae_unclassified)
        prop: dict[str, str] = {}
        last_known = "Unclassified_root"
        for r in config.RANKS[:6]:  # Kingdom..Genus
            if clean_ranks[r] is not None:
                prop[r] = clean_ranks[r]
                last_known = f"{r[0].lower()}_{clean_ranks[r]}" if False else clean_ranks[r]
            else:
                prop[r] = f"{last_known}_unclassified"

        genus_clean = clean_ranks["Genus"]
        species_clean = clean_ranks["Species"]
        binomial = (
            f"{genus_clean} {species_clean}"
            if (genus_clean and species_clean and not species_clean.startswith(genus_clean))
            else (species_clean or "NA")
        )
        lineage = ";".join([clean_ranks[r] for r in config.RANKS if clean_ranks[r] is not None]) or "Unclassified"

        out_rows.append({
            "feature_id": fid,
            "Kingdom": clean_ranks["Kingdom"] or "NA",
            "Phylum": clean_ranks["Phylum"] or "NA",
            "Class": clean_ranks["Class"] or "NA",
            "Order": clean_ranks["Order"] or "NA",
            "Family": clean_ranks["Family"] or "NA",
            "Genus": genus_clean or "NA",
            "Species": species_clean or "NA",
            "Species_binomial": binomial,
            "Kingdom_propagated": prop["Kingdom"],
            "Phylum_propagated": prop["Phylum"],
            "Class_propagated": prop["Class"],
            "Order_propagated": prop["Order"],
            "Family_propagated": prop["Family"],
            "Genus_propagated": prop["Genus"],
            "taxonomic_level": deepest,
            "taxon": (
                binomial if deepest == "Species"
                else (clean_ranks.get(deepest) or "Unclassified")
            ),
            "assigned_taxonomy": lineage,
            "reference_db": db_name,
            "db_version": db_ver,
            "is_organelle": str(clean_ranks.get("Family") == "Mitochondria" or clean_ranks.get("Order") == "Chloroplast"),
        })
    return pd.DataFrame(out_rows)


def _run_silva_r(fasta: Path, work_subdir: Path) -> Path:
    rscript = config.tool("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found")
    if work_subdir.exists():
        shutil.rmtree(work_subdir)
    work_subdir.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        rscript,
        str(config.REPO_ROOT / "part_3" / "silva" / "run_silva.R"),
        "--fasta", str(fasta),
        "--out", str(work_subdir),
        "--config", str(config.REPO_ROOT / "part_3" / "config.yaml"),
        "--genus-db", str(config.SILVA_GENUS_DB),
        "--species-db", str(config.SILVA_SPECIES_DB),
        "--min-boot", "50",
        "--threads", str(config.THREADS),
    ]
    subprocess.run(cmd, cwd=str(config.REPO_ROOT), check=True)
    return work_subdir / "taxonomy_silva.tsv"


def _run_gtdb_py(fasta: Path, out_raw: Path, blast_out: Path | None = None,
                 id_map: Path | None = None) -> Path:
    from part_4.gtdb.classify_gtdb import classify

    classify(
        fasta_path=fasta,
        out_path=out_raw,
        gtdb_dir=config.GTDB_DIR,
        blast_path=blast_out,
        reuse_blast=True,
        id_map_csv=id_map,
        species_id=config.GTDB_SPECIES_ID,
        genus_id=config.GTDB_GENUS_ID,
        min_cov=config.GTDB_MIN_COVERAGE,
        threads=config.THREADS,
        blastn_exe=config.tool("blastn"),
        makeblastdb_exe=config.tool("makeblastdb"),
    )
    return out_raw


def build_genus_counts(counts_tsv: Path, tax_tsv: Path, out_prefix: Path) -> dict:
    counts = pd.read_csv(counts_tsv, sep="\t", index_col=0)
    tax = pd.read_csv(tax_tsv, sep="\t").set_index("feature_id").reindex(counts.index)
    glabels = tax["Genus_propagated"].fillna("Unclassified_root_unclassified").astype(str)
    grouped = counts.groupby(glabels, sort=True).sum()
    grouped.index.name = "feature_id"
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    grouped.to_csv(out_prefix.with_suffix(".tsv"), sep="\t")
    grouped.to_csv(out_prefix.with_suffix(".csv"))
    return {
        "n_genera_total": int(grouped.shape[0]),
        "n_genera_named": int((~grouped.index.str.endswith("_unclassified")).sum()),
        "n_genera_ge10pct_prev": int(((grouped.to_numpy() > 0).mean(axis=1) >= config.PREVALENCE).sum()),
    }


def _export_lefse_taxonomy(std_tax: pd.DataFrame, out_tsv: Path) -> None:
    """Write a complete Kingdom..Genus taxonomy file for LEfSe clade analysis."""
    # Exclude completely unclassified root features so valid bacterial/archaeal clades are tested cleanly
    valid = std_tax[std_tax["Kingdom"] != "NA"].copy()
    lef = pd.DataFrame({
        "feature_id": valid["feature_id"],
        "Kingdom": valid["Kingdom_propagated"],
        "Phylum": valid["Phylum_propagated"],
        "Class": valid["Class_propagated"],
        "Order": valid["Order_propagated"],
        "Family": valid["Family_propagated"],
        "Genus": valid["Genus_propagated"],
    })
    lef.to_csv(out_tsv, sep="\t", index=False)


def run(force: bool = False) -> list[StepResult]:
    config.ensure_dirs()
    results: list[StepResult] = []
    genus_dir = config.TAX_DIR / "genus_counts"
    lefse_tax_dir = config.TAX_DIR / "lefse_clades"
    genus_dir.mkdir(parents=True, exist_ok=True)
    lefse_tax_dir.mkdir(parents=True, exist_ok=True)

    # Ensure GTDB BLAST DB is built once upfront before any parallel/sequential calls
    from part_4.gtdb.classify_gtdb import ensure_gtdb_reference
    ensure_gtdb_reference(config.GTDB_DIR, config.tool("makeblastdb"))

    slug_map = {"DADA2": "dada2", "Mothur": "mothur", "Deblur": "deblur", "UNOISE3": "unoise3"}

    for method in config.DENOISERS:
        slug = slug_map[method]
        counts_tsv = config.STD_DIR / f"{slug}_counts.tsv"
        fasta = config.STD_DIR / f"{slug}_rep_clean.fasta"
        count_ids = pd.read_csv(counts_tsv, sep="\t", usecols=[0])["feature_id"].astype(str).tolist()

        # ---- 1. SILVA v138.2 ----
        silva_std_out = config.TAX_DIR / f"{slug}_silva_taxonomy.tsv"
        silva_lef_out = lefse_tax_dir / f"{slug}_silva_lefse_taxonomy.tsv"
        silva_genus_prefix = genus_dir / f"{slug}_silva_genus_counts"

        if method == "Deblur":
            cached_silva = config.SEQ_INPUTS["Deblur"]["silva"]

            def _adopt_deblur_silva(cpath=cached_silva, cids=count_ids, sout=silva_std_out,
                                    lout=silva_lef_out, cts=counts_tsv, gpre=silva_genus_prefix):
                raw = pd.read_csv(cpath, sep="\t")
                std = standardize_taxonomy_df(raw, cids, "SILVA", "138.2")
                std.to_csv(sout, sep="\t", index=False)
                _export_lefse_taxonomy(std, lout)
                gstats = build_genus_counts(cts, sout, gpre)
                return {
                    "mode": "EXISTING_VALID_ADOPTED",
                    "pct_genus": round(100.0 * float((std["Genus"] != "NA").mean()), 2),
                    "pct_species": round(100.0 * float((std["Species"] != "NA").mean()), 2),
                    **gstats,
                }

            results.append(run_cached(
                f"tax_{slug}_silva",
                config.CACHE_DIR / f"tax_{slug}_silva",
                [counts_tsv, cached_silva],
                {"db": "SILVA_138.2", "minBoot": 50},
                [silva_std_out, silva_lef_out, silva_genus_prefix.with_suffix(".tsv")],
                _adopt_deblur_silva,
                force=force,
            ))
        else:
            def _exec_silva(fa=fasta, s=slug, cids=count_ids, sout=silva_std_out,
                            lout=silva_lef_out, cts=counts_tsv, gpre=silva_genus_prefix):
                raw_tsv = _run_silva_r(fa, config.WORK_DIR / f"silva_{s}")
                raw = pd.read_csv(raw_tsv, sep="\t")
                std = standardize_taxonomy_df(raw, cids, "SILVA", "138.2")
                std.to_csv(sout, sep="\t", index=False)
                _export_lefse_taxonomy(std, lout)
                gstats = build_genus_counts(cts, sout, gpre)
                return {
                    "mode": "FRESH_RUN_SILVA_R",
                    "pct_genus": round(100.0 * float((std["Genus"] != "NA").mean()), 2),
                    "pct_species": round(100.0 * float((std["Species"] != "NA").mean()), 2),
                    **gstats,
                }

            results.append(run_cached(
                f"tax_{slug}_silva",
                config.CACHE_DIR / f"tax_{slug}_silva",
                [counts_tsv, fasta, config.REPO_ROOT / "part_3" / "silva" / "run_silva.R"],
                {"db": "SILVA_138.2", "minBoot": 50},
                [silva_std_out, silva_lef_out, silva_genus_prefix.with_suffix(".tsv")],
                _exec_silva,
                force=force,
            ))

        # ---- 2. GTDB r232 ----
        gtdb_std_out = config.TAX_DIR / f"{slug}_gtdb_taxonomy.tsv"
        gtdb_lef_out = lefse_tax_dir / f"{slug}_gtdb_lefse_taxonomy.tsv"
        gtdb_genus_prefix = genus_dir / f"{slug}_gtdb_genus_counts"

        q_fasta = (config.STD_DIR / "deblur_rep_alias.fasta") if method == "Deblur" else fasta
        id_map = (config.STD_DIR / "deblur_feature_map.csv") if method == "Deblur" else None
        blast_cache = (
            config.GTDB_CACHED_UNOISE3_BLAST
            if method == "UNOISE3"
            else (config.WORK_DIR / f"gtdb_{slug}_blast.tsv")
        )

        def _exec_gtdb(qfa=q_fasta, s=slug, bcache=blast_cache, imap=id_map, cids=count_ids,
                       gout=gtdb_std_out, lout=gtdb_lef_out, cts=counts_tsv, gpre=gtdb_genus_prefix,
                       mname=method):
            raw_out = config.WORK_DIR / f"gtdb_{s}_raw.tsv"
            _run_gtdb_py(qfa, raw_out, blast_out=bcache, id_map=imap)
            raw = pd.read_csv(raw_out, sep="\t")
            if mname == "UNOISE3":
                # Also refresh part_4/gtdb/zotu_gtdb_taxonomy.tsv in place so fixed IDs are persisted
                shutil.copyfile(raw_out, config.GTDB_DIR / "zotu_gtdb_taxonomy.tsv")
            std = standardize_taxonomy_df(raw, cids, "GTDB", "r232")
            # Carry BLAST identity & coverage columns forward
            extra_cols = [c for c in ("Percent_identity", "Query_coverage", "GTDB_reference") if c in raw.columns]
            if extra_cols:
                rmap = raw.drop_duplicates("feature_id").set_index("feature_id")[extra_cols]
                std = std.join(rmap, on="feature_id")
            std.to_csv(gout, sep="\t", index=False)
            _export_lefse_taxonomy(std, lout)
            gstats = build_genus_counts(cts, gout, gpre)
            return {
                "mode": "REPARSED_CACHED_BLAST" if mname == "UNOISE3" else "FRESH_BLASTN_GTDB",
                "pct_genus": round(100.0 * float((std["Genus"] != "NA").mean()), 2),
                "pct_species": round(100.0 * float((std["Species"] != "NA").mean()), 2),
                **gstats,
            }

        gtdb_inputs = [counts_tsv, q_fasta, config.REPO_ROOT / "part_4" / "gtdb" / "classify_gtdb.py"]
        if method == "UNOISE3" and config.GTDB_CACHED_UNOISE3_BLAST.exists():
            gtdb_inputs.append(config.GTDB_CACHED_UNOISE3_BLAST)
        results.append(run_cached(
            f"tax_{slug}_gtdb",
            config.CACHE_DIR / f"tax_{slug}_gtdb",
            gtdb_inputs,
            {"db": "GTDB_r232", "species_id": config.GTDB_SPECIES_ID, "genus_id": config.GTDB_GENUS_ID},
            [gtdb_std_out, gtdb_lef_out, gtdb_genus_prefix.with_suffix(".tsv")],
            _exec_gtdb,
            force=force,
        ))

    # ---- 3. Mock-12 Taxonomy (SILVA v138.2 & GTDB r232 across DADA2, Mothur, UNOISE3) ----
    mock_tax_dir = config.MOCK_DIR / "taxonomy"
    mock_tax_dir.mkdir(parents=True, exist_ok=True)
    mock_sources = [
        ("dada2", config.MOCK_DIR / "dada2" / "dada2_mock12_counts.tsv",
         config.MOCK_DIR / "dada2" / "representative_sequences.fasta"),
        ("unoise3", config.MOCK_DIR / "unoise3" / "unoise3_mock12_counts.tsv",
         config.MOCK_DIR / "unoise3" / "zotus_clean_headers.fasta"),
        ("mothur", config.MOCK_DIR / "mothur" / "mothur_counts.tsv",
         config.MOCK_DIR / "mothur" / "mothur_rep_clean.fasta"),
    ]
    for mslug, mcounts, mfasta in mock_sources:
        if not (mcounts.exists() and mfasta.exists()):
            continue
        mcids = pd.read_csv(mcounts, sep="\t", usecols=[0])["feature_id"].astype(str).tolist()
        ms_out = mock_tax_dir / f"{mslug}_mock12_silva_taxonomy.tsv"
        mg_out = mock_tax_dir / f"{mslug}_mock12_gtdb_taxonomy.tsv"

        def _mock_tax(fa=mfasta, s=mslug, cids=mcids, so=ms_out, go=mg_out):
            s_raw = _run_silva_r(fa, config.WORK_DIR / f"mock12_silva_{s}")
            s_std = standardize_taxonomy_df(pd.read_csv(s_raw, sep="\t"), cids, "SILVA", "138.2")
            s_std.to_csv(so, sep="\t", index=False)

            g_raw = config.WORK_DIR / f"mock12_gtdb_{s}_raw.tsv"
            _run_gtdb_py(fa, g_raw, blast_out=config.WORK_DIR / f"mock12_gtdb_{s}_blast.tsv")
            g_df = pd.read_csv(g_raw, sep="\t")
            g_std = standardize_taxonomy_df(g_df, cids, "GTDB", "r232")
            extra = [c for c in ("Percent_identity", "Query_coverage", "GTDB_reference") if c in g_df.columns]
            if extra:
                g_std = g_std.join(g_df.drop_duplicates("feature_id").set_index("feature_id")[extra], on="feature_id")
            g_std.to_csv(go, sep="\t", index=False)
            return {
                "n_features": len(cids),
                "silva_genus_pct": round(100.0 * float((s_std["Genus"] != "NA").mean()), 2),
                "gtdb_genus_pct": round(100.0 * float((g_std["Genus"] != "NA").mean()), 2),
            }

        results.append(run_cached(
            f"mock12_tax_{mslug}",
            config.CACHE_DIR / f"mock12_tax_{mslug}",
            [mcounts, mfasta],
            {"silva": "138.2", "gtdb": "r232"},
            [ms_out, mg_out],
            _mock_tax,
            force=force,
        ))

    # Build consolidated 8-table cohort_70 taxonomy completeness summary
    comp_rows = []
    for method in config.DENOISERS:
        slug = slug_map[method]
        cts = pd.read_csv(config.STD_DIR / f"{slug}_counts.tsv", sep="\t", index_col=0)
        tot_reads = float(cts.values.sum())
        f_reads = cts.sum(axis=1)
        for db in config.TAXONOMIES:
            tpath = config.TAX_DIR / f"{slug}_{db.lower()}_taxonomy.tsv"
            if not tpath.exists():
                continue
            tdf = pd.read_csv(tpath, sep="\t").set_index("feature_id").reindex(cts.index)
            row = {
                "sequence_method": method,
                "taxonomy_database": db,
                "n_features": int(len(tdf)),
            }
            for r in config.RANKS:
                assigned = (tdf[r].notna()) & (tdf[r].astype(str) != "NA")
                row[f"{r.lower()}_features_pct"] = round(100.0 * float(assigned.mean()), 2)
                row[f"{r.lower()}_reads_pct"] = round(100.0 * float(f_reads[assigned].sum()) / max(tot_reads, 1.0), 2)
            gdf = pd.read_csv(genus_dir / f"{slug}_{db.lower()}_genus_counts.tsv", sep="\t", index_col=0)
            row["distinct_genera_total"] = int(gdf.shape[0])
            row["distinct_named_genera"] = int((~gdf.index.astype(str).str.endswith("_unclassified")).sum())
            comp_rows.append(row)
    pd.DataFrame(comp_rows).to_csv(config.TAX_DIR / "cohort_70_taxonomy_completeness_8tables.csv", index=False)

    return results


if __name__ == "__main__":
    for r in run(force="--force" in sys.argv):
        print(r.step, r.status, f"({r.runtime_s:.1f}s)", r.message)
