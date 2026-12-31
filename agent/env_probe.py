#!/usr/bin/env python3
"""
Module 2: Live 16S Tool, Runtime & Reference Database Environment Probe.
Equivalent to MicroBioAgent's dynamic environment inspection (TOOLS.md grounding).
Strictly 16S-only; probes Windows-native and Linux executables without blocking.
"""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

WINDOWS_TOOL_CANDIDATES: dict[str, list[str]] = {
    "Rscript": [
        r"D:\R-4.5.2\bin\Rscript.exe",
        r"C:\Program Files\R\R-4.5.2\bin\Rscript.exe",
        r"C:\Program Files\R\R-4.4.2\bin\Rscript.exe",
    ],
    "vsearch": [
        r"D:\MicrobiomePilot\tools\bin\vsearch.exe",
    ],
    "blastn": [
        r"D:\MicrobiomePilot\tools\blast\bin\blastn.exe",
    ],
    "makeblastdb": [
        r"D:\MicrobiomePilot\tools\blast\bin\makeblastdb.exe",
    ],
    "mothur": [
        r"D:\MicrobiomePilot\tools\mothur\mothur\mothur.exe",
    ],
    "deblur": [],
}

TARGET_R_PACKAGES = [
    "dada2",
    "Biostrings",
    "ALDEx2",
    "ANCOMBC",
    "Maaslin2",
    "LinDA",
    "DESeq2",
    "lefser",
    "vegan",
]


def resolve_executable(name: str) -> str | None:
    """Resolve executable via MM_<NAME> env var, PATH, or known local Windows installs."""
    override = os.environ.get(f"MM_{name.upper()}")
    if override and (Path(override).exists() or shutil.which(override)):
        return override
    for cand in (name, f"{name}.exe"):
        found = shutil.which(cand)
        if found:
            return found
    for win_path in WINDOWS_TOOL_CANDIDATES.get(name, []):
        if Path(win_path).exists():
            return win_path
    return None


def _probe_version(exe: str, flag: str) -> str:
    try:
        proc = subprocess.run([exe, flag], capture_output=True, text=True, timeout=10)
        lines = [ln.strip() for ln in (proc.stdout or proc.stderr or "").splitlines() if ln.strip()]
        return lines[0][:90] if lines else "available"
    except Exception:
        return "available"


def probe_environment(repo_root: Path = REPO_ROOT, check_r_packages: bool = True) -> dict:
    """Return a compact (<500-token) environment & reference DB readiness report."""
    repo_root = Path(repo_root)
    tool_flags = {
        "Rscript": "--version",
        "vsearch": "--version",
        "blastn": "-version",
        "makeblastdb": "-version",
        "mothur": "--version",
        "deblur": "--version",
    }
    tools: dict[str, dict] = {}
    for name, flag in tool_flags.items():
        exe = resolve_executable(name)
        tools[name] = {
            "available": exe is not None,
            "executable": exe,
            "version": _probe_version(exe, flag) if exe else None,
        }

    r_packages: dict[str, str] = {}
    if check_r_packages and tools["Rscript"]["available"]:
        pkg_vec = ",".join(f'"{p}"' for p in TARGET_R_PACKAGES)
        expr = (
            f"pkgs <- c({pkg_vec}); "
            'for (p in pkgs) cat(p, "=", as.character(tryCatch(packageVersion(p), error=function(e) "MISSING")), "\\n", sep="")'
        )
        try:
            proc = subprocess.run(
                [tools["Rscript"]["executable"], "-e", expr],
                capture_output=True,
                text=True,
                timeout=20,
            )
            for ln in (proc.stdout or "").splitlines():
                if "=" in ln:
                    k, v = ln.split("=", 1)
                    r_packages[k.strip()] = v.strip()
        except Exception:
            pass

    data_root = Path(os.environ.get("MM_DATA_ROOT", r"D:\MicrobiomePilot\data"))
    if not data_root.exists():
        data_root = repo_root / "data"

    silva_genus = data_root / "silva" / "dada2" / "silva_nr99_v138.2_toGenus_trainset.fa.gz"
    silva_species = data_root / "silva" / "dada2" / "silva_v138.2_assignSpecies.fa.gz"
    gtdb_bac = repo_root / "part_4" / "gtdb" / "bac120_ssu_reps_r232.fna.gz"
    gtdb_ar = repo_root / "part_4" / "gtdb" / "ar53_ssu_reps_r232.fna.gz"

    is_win = platform.system() == "Windows"
    deblur_cached = (
        repo_root
        / "outputs_deblur_full"
        / "deblur"
        / "cohort_70"
        / "forward"
        / "runs"
        / "cohort_70_forward_full_cohort_20261212T193717898356Z"
        / "deblur_output"
        / "feature_table.tsv"
    ).exists()

    return {
        "os": platform.system(),
        "is_windows": is_win,
        "python": platform.python_version(),
        "cpu_count": os.cpu_count() or 1,
        "recommended_threads": min(2, os.cpu_count() or 1),
        "tools": tools,
        "r_packages": r_packages,
        "databases": {
            "silva_v138_2_ready": silva_genus.exists() and silva_species.exists(),
            "gtdb_r232_ready": gtdb_bac.exists() and gtdb_ar.exists(),
            "deblur_cohort70_cached": deblur_cached,
        },
        "deblur_fresh_supported": (not is_win) and tools["deblur"]["available"],
    }
