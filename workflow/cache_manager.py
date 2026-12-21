"""Hash/version-aware cache for every Stage 1 step.

Each cached step writes ``<output_dir>/.mm_cache.json`` with the MD5 of its
inputs, its parameters, tool versions, status and wall-clock runtime. On the
next run the step is classified as one of:

* ``EXISTING_VALID`` - outputs present and inputs/params unchanged -> reuse
* ``MISSING``        - never run (or outputs deleted)
* ``STALE``          - inputs/params changed since the cached run -> re-run
* ``FAILED``         - previous attempt failed -> re-run
* ``NOT_SUPPORTED``  - method/tool cannot run natively on this platform
"""
from __future__ import annotations

import hashlib
import json
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable

from . import config

STATUSES = ("EXISTING_VALID", "MISSING", "STALE", "FAILED", "NOT_SUPPORTED")
CACHE_NAME = ".mm_cache.json"


def md5(path: Path | str, chunk: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def fingerprint(inputs: Iterable[Path], params: dict) -> dict:
    files = {}
    for p in inputs:
        p = Path(p)
        files[config.rel(p)] = md5(p) if p.exists() else "ABSENT"
    pblob = json.dumps(params, sort_keys=True, default=str)
    return {"inputs": files, "params_md5": hashlib.md5(pblob.encode()).hexdigest(), "params": params}


@dataclass
class StepResult:
    step: str
    status: str                  # SUCCESS | EXISTING_VALID | FAILED | NOT_SUPPORTED | SKIPPED
    out_dir: Path
    runtime_s: float = 0.0
    message: str = ""
    record: dict = field(default_factory=dict)


def cache_status(out_dir: Path, expected: Iterable[Path], fp: dict) -> str:
    cache_file = Path(out_dir) / CACHE_NAME
    if not cache_file.exists():
        return "MISSING"
    try:
        rec = json.loads(cache_file.read_text())
    except json.JSONDecodeError:
        return "STALE"
    if rec.get("status") == "NOT_SUPPORTED":
        return "NOT_SUPPORTED"
    if rec.get("status") not in ("SUCCESS", "EXISTING_VALID"):
        return "FAILED"
    if any(not Path(p).exists() for p in expected):
        return "MISSING"
    if rec.get("inputs") != fp["inputs"] or rec.get("params_md5") != fp["params_md5"]:
        return "STALE"
    return "EXISTING_VALID"


def write_record(out_dir: Path, fp: dict, status: str, runtime: float,
                 versions: dict | None = None, message: str = "", extra: dict | None = None) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rec = dict(fp)
    rec.update({
        "status": status,
        "runtime_s": round(runtime, 2),
        "versions": versions or {},
        "message": message,
        "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    })
    if extra:
        rec.update(extra)
    (out_dir / CACHE_NAME).write_text(json.dumps(rec, indent=2, default=str))
    return rec


def run_cached(step: str, out_dir: Path, inputs: Iterable[Path], params: dict,
               expected: Iterable[Path], func: Callable[[], dict | None],
               force: bool = False, versions: dict | None = None) -> StepResult:
    """Run ``func`` unless a valid cache exists. ``func`` may return extra record fields."""
    inputs = list(inputs)
    expected = list(expected)
    fp = fingerprint(inputs, params)
    status = cache_status(out_dir, expected, fp)
    if status == "EXISTING_VALID" and not force:
        rec = json.loads((Path(out_dir) / CACHE_NAME).read_text())
        return StepResult(step, "EXISTING_VALID", Path(out_dir), rec.get("runtime_s", 0.0),
                          "cache hit", rec)
    t0 = time.time()
    try:
        extra = func() or {}
        missing = [config.rel(p) for p in expected if not Path(p).exists()]
        if missing:
            raise RuntimeError(f"expected outputs missing: {missing[:5]}")
        rt = time.time() - t0
        rec = write_record(out_dir, fp, "SUCCESS", rt, versions, f"previous cache state: {status}", extra)
        return StepResult(step, "SUCCESS", Path(out_dir), rt, f"ran (cache was {status})", rec)
    except Exception as exc:  # noqa: BLE001 - recorded, never silently swallowed
        rt = time.time() - t0
        msg = f"{type(exc).__name__}: {exc}"
        (Path(out_dir)).mkdir(parents=True, exist_ok=True)
        (Path(out_dir) / "error.txt").write_text(traceback.format_exc())
        rec = write_record(out_dir, fp, "FAILED", rt, versions, msg)
        return StepResult(step, "FAILED", Path(out_dir), rt, msg, rec)


def mark_not_supported(step: str, out_dir: Path, reason: str) -> StepResult:
    fp = fingerprint([], {"reason": reason})
    rec = write_record(out_dir, fp, "NOT_SUPPORTED", 0.0, message=reason)
    return StepResult(step, "NOT_SUPPORTED", Path(out_dir), 0.0, reason, rec)


def register_existing(step: str, out_dir: Path, inputs: Iterable[Path], note: str,
                      versions: dict | None = None) -> StepResult:
    """Adopt a teammate's completed upstream output as ``EXISTING_VALID``."""
    inputs = list(inputs)
    missing = [config.rel(p) for p in inputs if not Path(p).exists()]
    if missing:
        return StepResult(step, "MISSING", Path(out_dir), 0.0, f"missing cached inputs: {missing}")
    fp = fingerprint(inputs, {"adopted": note})
    rec = write_record(out_dir, fp, "EXISTING_VALID", 0.0, versions, note)
    return StepResult(step, "EXISTING_VALID", Path(out_dir), 0.0, note, rec)
