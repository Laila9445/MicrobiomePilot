"""4 x 2 x 6 Compatibility Rules & Platform Binary Audit.

Implements Brief Sections 9 & 12:
* Audits availability and version strings of ``Rscript``, ``vsearch``, ``blastn``,
  ``makeblastdb``, ``mothur``, and ``deblur`` (including ``.exe`` lookup on Windows).
* Encodes the exact Windows-native vs cached-output rule for **Deblur 1.1.1**:
  Deblur has no native Windows binary (upstream is Linux/macOS Conda-only).
  Therefore:
  - Fresh Deblur sequence-processing execution on native Windows is classified
    as ``NOT_SUPPORTED`` (and on Linux without the isolated Python 3.8 ``deblur``
    binary when not installed, ``NOT_SUPPORTED`` for fresh runs),
  - While Nada's validated 70-sample ``cohort_70`` Deblur feature table on GitHub
    ``main`` is adopted as ``EXISTING_VALID`` so all downstream taxonomy and
    differential-abundance combinations run natively across all 48 combinations!
* Validates which combinations of ``4 Denoisers x 2 Taxonomies x 6 DA Methods``
  are mathematically independent at the feature level vs taxonomy-dependent
  (``LEfSe`` clade hierarchy and Genus-aggregated sensitivity tier).
"""
from __future__ import annotations

import json
import platform
import subprocess
from pathlib import Path

import pandas as pd

from . import config


def probe_version(cmd: list[str]) -> str | None:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
        out = (proc.stdout or proc.stderr or "").strip().splitlines()
        return out[0].strip() if out else "available"
    except Exception:  # noqa: BLE001
        return None


def inspect_environment() -> dict:
    tools = {}
    specs = {
        "Rscript": ["--version"],
        "vsearch": ["--version"],
        "blastn": ["-version"],
        "makeblastdb": ["-version"],
        "mothur": ["--version"],
        "deblur": ["--version"],
    }
    for name, flags in specs.items():
        exe = config.tool(name)
        tools[name] = {
            "executable": exe,
            "available": exe is not None,
            "version": probe_version([exe, *flags]) if exe else None,
        }

    r_pkgs = {}
    rscript = config.tool("Rscript")
    if rscript:
        expr = (
            'pkgs <- c("dada2","ALDEx2","ANCOMBC","Maaslin2","DESeq2","lefser","LinDA","vegan","Biostrings");'
            'for (p in pkgs) cat(p, "=", as.character(tryCatch(packageVersion(p), error=function(e) "MISSING")), "\\n", sep="")'
        )
        try:
            proc = subprocess.run([rscript, "-e", expr], capture_output=True, text=True, timeout=30)
            for ln in (proc.stdout or "").splitlines():
                if "=" in ln:
                    k, v = ln.split("=", 1)
                    r_pkgs[k.strip()] = v.strip()
        except Exception:  # noqa: BLE001
            pass

    return {
        "os": platform.system(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "is_windows": config.IS_WINDOWS,
        "tools": tools,
        "r_packages": r_pkgs,
    }


def deblur_fresh_run_policy(env: dict | None = None) -> tuple[bool, str]:
    """Return ``(can_execute_fresh, reason)`` for Deblur sequence processing."""
    env = env or inspect_environment()
    if env["is_windows"]:
        return (
            False,
            "NOT_SUPPORTED on native Windows: Deblur 1.1.1 is Linux/Conda-only upstream "
            "(no native Windows executable). Use EXISTING_VALID cached cohort_70 feature table.",
        )
    if not env["tools"]["deblur"]["available"]:
        return (
            False,
            "NOT_SUPPORTED in active environment: legacy Python 3.8 deblur CLI is isolated from "
            "the R 4.3+/Python 3.11+ engine (Brief README Section 'Software and setup'). "
            "Cohort_70 uses EXISTING_VALID cached table.",
        )
    return True, "Deblur CLI available in non-Windows environment."


def build_theoretical_grid(env: dict | None = None) -> pd.DataFrame:
    """Return the 48-row compatibility specification table prior to execution."""
    env = env or inspect_environment()
    rows = []
    for seq in config.DENOISERS:
        seq_cached = Path(config.SEQ_INPUTS[seq]["counts"]).exists()
        for tax in config.TAXONOMIES:
            for da in config.DA_METHODS:
                depends_on_taxonomy_for_stats = da == "LEfSe"
                rows.append({
                    "combination_id": f"{seq}__{tax}__{da}",
                    "sequence_method": seq,
                    "taxonomy_database": tax,
                    "da_method": da,
                    "cohort_70_table_cached": seq_cached,
                    "windows_native_da": True,
                    "windows_native_fresh_seq": seq != "Deblur",
                    "feature_stats_depend_on_taxonomy": depends_on_taxonomy_for_stats,
                    "compatibility_rule": (
                        "COMPATIBLE_VIA_CACHED_DEBLUR"
                        if seq == "Deblur"
                        else "COMPATIBLE_WINDOWS_NATIVE"
                    ),
                    "statistical_note": (
                        "Clade-hierarchy CPM + Kruskal-Wallis/Wilcoxon/LDA across Kingdom..Genus ranks; "
                        "SILVA and GTDB produce distinct statistical runs."
                        if depends_on_taxonomy_for_stats
                        else "Feature-level count model is invariant to taxonomy database; native feature "
                        "statistics cached once per denoiser and annotated with SILVA v138.2 & GTDB r232 "
                        "(plus separate Genus-aggregated sensitivity run per taxonomy)."
                    ),
                })
    return pd.DataFrame(rows)


def save_environment_snapshot() -> dict:
    config.ensure_dirs()
    env = inspect_environment()
    (config.COMP_DIR / "environment_audit.json").write_text(json.dumps(env, indent=2))
    grid = build_theoretical_grid(env)
    grid.to_csv(config.COMP_DIR / "theoretical_48_compatibility_spec.csv", index=False)
    return env


if __name__ == "__main__":
    info = save_environment_snapshot()
    print(json.dumps(info, indent=2))
