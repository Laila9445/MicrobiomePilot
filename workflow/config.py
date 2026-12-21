"""Central configuration for the Microbiome Multiverse Stage 1 engine.

Every path is resolved relative to the repository root so the same code runs on
Windows (``G:\\My Drive\\MicrobiomePilot`` mirrored next to the repo) and Linux.
Override locations with environment variables instead of editing code:

    MM_DATA_ROOT      folder holding ``ibd/``, ``mock/``, ``silva/`` (Drive ``data/``)
    MM_SEQPROC_ROOT   folder holding Drive ``results/sequence_processing/{dada2,mothur}``
    MM_RSCRIPT / MM_VSEARCH / MM_BLASTN / MM_MAKEBLASTDB / MM_MOTHUR / MM_DEBLUR
                      explicit executables (``*.exe`` on Windows)
"""
from __future__ import annotations

import os
import platform
import shutil
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
IS_WINDOWS = platform.system() == "Windows"

DATA_ROOT = Path(os.environ.get("MM_DATA_ROOT", REPO_ROOT / "data"))
SEQPROC_ROOT = Path(os.environ.get("MM_SEQPROC_ROOT", REPO_ROOT / "results" / "sequence_processing"))

# ---------------------------------------------------------------- outputs
RESULTS = REPO_ROOT / "results"
STD_DIR = RESULTS / "standardized_inputs"
QC_OUT = RESULTS / "qc"
TAX_DIR = RESULTS / "taxonomy"
DA_DIR = RESULTS / "differential_abundance"
MOCK_DIR = RESULTS / "mock_12"
BENCH_DIR = RESULTS / "benchmark"
COMP_DIR = RESULTS / "comparisons"
FIG_DIR = RESULTS / "figures"
CACHE_DIR = RESULTS / ".cache"
LOG_DIR = RESULTS / "logs"
WORK_DIR = RESULTS / "work"          # large intermediates (git-ignored)
R_DIR = REPO_ROOT / "workflow" / "R"

# ---------------------------------------------------------------- inputs
QC_DIR = REPO_ROOT / "quality control"
TRIMMED_MANIFEST = QC_DIR / "trimmed_fastq_manifest.csv"
TRIM_SUMMARY = QC_DIR / "02_trimming_retention_summary.csv"
MOCK_TRIMMED_MANIFEST = QC_DIR / "trimmed_mock_12_manifest.csv"

DRIVE_METADATA = DATA_ROOT / "ibd" / "metadata" / "sample_metadata.csv"
DRIVE_FASTQ_MANIFEST = DATA_ROOT / "ibd" / "fastq_manifest.csv"
GITHUB_METADATA = REPO_ROOT / "part_4" / "sample_metadata.csv"

MOCK_RAW_R1 = DATA_ROOT / "mock" / "mock-12" / "Extreme.1" / "mock-forward-read.fastq.gz"
MOCK_RAW_R2 = DATA_ROOT / "mock" / "mock-12" / "Extreme.1" / "mock-reverse-read.fastq.gz"
MOCK_EXPECTED_FASTA = DATA_ROOT / "mock" / "mock-12" / "source" / "expected-sequences.fasta"
MOCK_EXPECTED_TAX = DATA_ROOT / "mock" / "mock-12" / "source" / "taxonomy.tsv"
MOCK12_UPLOAD_DIR = Path(os.environ.get("MM_MOCK12_DIR", REPO_ROOT / "Mock12"))
MOCK_TRIMMOMATIC_R1 = MOCK12_UPLOAD_DIR / "Trimmomatic" / "paired" / "mock-forward.trim.fq.gz"
MOCK_TRIMMOMATIC_R2 = MOCK12_UPLOAD_DIR / "Trimmomatic" / "paired" / "mock-reverse.trim.fq.gz"
MOCK_TRIMMOMATIC_STATS = MOCK12_UPLOAD_DIR / "Trimmomatic" / "logs" / "statsSummaryFile"

SILVA_GENUS_DB = DATA_ROOT / "silva" / "dada2" / "silva_nr99_v138.2_toGenus_trainset.fa.gz"
SILVA_SPECIES_DB = DATA_ROOT / "silva" / "dada2" / "silva_v138.2_assignSpecies.fa.gz"
GTDB_DIR = REPO_ROOT / "part_4" / "gtdb"
GTDB_SEQS = [GTDB_DIR / "bac120_ssu_reps_r232.fna.gz", GTDB_DIR / "ar53_ssu_reps_r232.fna.gz"]
GTDB_TAXA = [GTDB_DIR / "bac120_taxonomy_r232.tsv.gz", GTDB_DIR / "ar53_taxonomy_r232.tsv.gz"]
GTDB_CACHED_UNOISE3_BLAST = GTDB_DIR / "zotu_gtdb_blast.tsv"

SEQ_INPUTS = {
    "DADA2": {
        "counts": SEQPROC_ROOT / "dada2" / "feature_table.csv",
        "fasta": SEQPROC_ROOT / "dada2" / "representative_sequences.fasta",
        "stats": SEQPROC_ROOT / "dada2" / "method_metadata.json",
        "owner": "Yousef Eldeeb",
    },
    "Mothur": {
        "counts": SEQPROC_ROOT / "mothur" / "cohort_70.trim.contigs.good.unique.precluster.denovo.vsearch.dgc.shared",
        "fasta": SEQPROC_ROOT / "mothur" / "cohort_70.trim.contigs.good.unique.precluster.denovo.vsearch.dgc.0.03.rep.fasta",
        "stats": SEQPROC_ROOT / "mothur" / "statistics" / "screening_retention_by_sample.csv",
        "owner": "Yousef Eldeeb",
    },
    "Deblur": {
        "counts": REPO_ROOT / "outputs_deblur_full" / "deblur" / "cohort_70" / "forward" / "runs"
        / "cohort_70_forward_full_cohort_20261212T193717898356Z" / "deblur_output" / "feature_table.tsv",
        "fasta": None,  # feature_id column *is* the 230-bp sequence
        "silva": REPO_ROOT / "outputs_deblur_full" / "silva" / "cohort_70" / "forward"
        / "silva_138.2_20261215" / "taxonomy_silva.tsv",
        "owner": "Nada Mohamed Abdelhaleem",
    },
    "UNOISE3": {
        "counts": REPO_ROOT / "part_4" / "results" / "pilot" / "zotu_table.tsv",
        "fasta": REPO_ROOT / "part_4" / "results" / "pilot" / "zotus_no_chimeras.fasta",
        "stats": REPO_ROOT / "part_4" / "results" / "pilot" / "read_tracking.csv",
        "owner": "Hagar Hashim",
    },
}

# ---------------------------------------------------------------- design
DENOISERS = ["DADA2", "Mothur", "Deblur", "UNOISE3"]
TAXONOMIES = ["SILVA", "GTDB"]
DA_METHODS = ["ALDEx2", "LEfSe", "ANCOM-BC2", "MaAsLin2", "LinDA", "DESeq2"]
FEATURE_LEVEL_METHODS = ["ALDEx2", "ANCOM-BC2", "MaAsLin2", "LinDA", "DESeq2"]
RANKS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]

PREVALENCE = 0.10          # >= 7/70 samples
ALPHA = 0.05
GTDB_SPECIES_ID = 98.7
GTDB_GENUS_ID = 94.5
GTDB_MIN_COVERAGE = 80.0
SEED = 20261221
THREADS = int(os.environ.get("MM_THREADS", os.cpu_count() or 1))


def tool(name: str) -> str | None:
    """Resolve an executable (honours MM_<NAME> overrides and Windows ``.exe``)."""
    override = os.environ.get(f"MM_{name.upper()}")
    if override:
        return override if Path(override).exists() or shutil.which(override) else None
    for candidate in (name, f"{name}.exe"):
        found = shutil.which(candidate)
        if found:
            return found
    return None


def rel(path: Path | str) -> str:
    """Repository-relative POSIX path for portable logs/registries."""
    p = Path(path)
    try:
        return p.resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        try:
            return p.relative_to(REPO_ROOT).as_posix()
        except ValueError:
            return p.as_posix()


def ensure_dirs() -> None:
    for d in (STD_DIR, QC_OUT, TAX_DIR, DA_DIR, MOCK_DIR, BENCH_DIR, COMP_DIR,
              FIG_DIR, CACHE_DIR, LOG_DIR, WORK_DIR):
        d.mkdir(parents=True, exist_ok=True)
