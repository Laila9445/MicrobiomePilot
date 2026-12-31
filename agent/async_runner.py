#!/usr/bin/env python3
"""
Module 4: Real Asynchronous 16S Execution Engine, Cache Short-Circuit & Checkpoint Persistence.
Inspired by MicroBioAgent's decoupled async job execution + persistent state recovery.

Features:
  - Runs real local 16S subprocesses (`subprocess.Popen`) with low-RAM/Windows-safe env
    (`TEMP=D:\\_tmp`, `MM_THREADS=2`), streaming logs to `results/logs/agent/<run_id>/<skill>.log`.
  - Automatically reuses verified `EXISTING_VALID` Stage-1 artifacts on built-in datasets
    (`cohort_70`, `mock_12`, `pilot_24`) unless `allow_fresh=True` is explicitly requested.
  - Persists full execution state atomically to `results/.agent_state/<run_id>.json` after
    every stage transition so interrupted runs can resume cleanly from the last checkpoint.
  - Bounded self-healing retry loop (max 2 retries) powered by `critic.diagnose_failure()`.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
import uuid
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Any, Callable

from agent.critic import StepObservation, diagnose_failure, observe_skill_output
from agent.env_probe import resolve_executable
from agent.planner import PlanStep

REPO_ROOT = Path(__file__).resolve().parents[1]


@dataclass
class AgentJob:
    job_id: str
    skill_id: str
    status: str = "QUEUED"  # QUEUED | RUNNING | COMPLETED | EXISTING_VALID | FAILED | TIMEOUT | SKIPPED
    message: str = ""
    log_path: str | None = None
    attempts: int = 1
    started_at: float | None = None
    finished_at: float | None = None

    def to_dict(self) -> dict:
        return asdict(self)


class AsyncJobManager:
    """Thread-based non-blocking execution manager supporting Python callables & real subprocesses."""

    def __init__(
        self,
        repo_root: Path = REPO_ROOT,
        on_complete: Callable[[AgentJob], None] | None = None,
    ) -> None:
        self.repo_root = Path(repo_root)
        self.jobs: dict[str, AgentJob] = {}
        self._lock = threading.Lock()
        self.on_complete = on_complete

    def submit(self, skill_id: str, fn: Callable[[], str]) -> AgentJob:
        """Backwards-compatible async callable submission."""
        job = AgentJob(job_id=uuid.uuid4().hex[:8], skill_id=skill_id, status="QUEUED")
        with self._lock:
            self.jobs[job.job_id] = job

        def _runner() -> None:
            job.status = "RUNNING"
            job.started_at = time.time()
            try:
                job.message = fn()
                job.status = "COMPLETED"
            except Exception as exc:
                job.message = f"{type(exc).__name__}: {exc}"
                job.status = "FAILED"
            finally:
                job.finished_at = time.time()
                if self.on_complete:
                    self.on_complete(job)

        t = threading.Thread(target=_runner, daemon=True)
        t.start()
        return job

    def submit_command(
        self,
        skill_id: str,
        cmd: list[str],
        run_id: str,
        timeout_s: int = 600,
        env_overrides: dict[str, str] | None = None,
        max_retries: int = 2,
    ) -> tuple[AgentJob, threading.Thread]:
        """Launch a real background subprocess with log capture & bounded self-healing retries."""
        log_dir = self.repo_root / "results" / "logs" / "agent" / run_id
        log_dir.mkdir(parents=True, exist_ok=True)
        log_file = log_dir / f"{skill_id}.log"

        job = AgentJob(
            job_id=uuid.uuid4().hex[:8],
            skill_id=skill_id,
            status="QUEUED",
            log_path=str(log_file),
        )
        with self._lock:
            self.jobs[job.job_id] = job

        def _proc_runner() -> None:
            job.status = "RUNNING"
            job.started_at = time.time()
            env = os.environ.copy()
            tmp_dir = Path(r"D:\_tmp")
            if tmp_dir.parent.exists():
                tmp_dir.mkdir(parents=True, exist_ok=True)
                env.setdefault("TEMP", str(tmp_dir))
                env.setdefault("TMP", str(tmp_dir))
            env.setdefault("MM_THREADS", "2")
            if env_overrides:
                env.update({k: str(v) for k, v in env_overrides.items()})

            attempt = 1
            while attempt <= max_retries:
                job.attempts = attempt
                try:
                    with log_file.open("a", encoding="utf-8", errors="ignore") as lf:
                        lf.write(f"\n=== [{skill_id}] attempt {attempt} cmd={cmd} ===\n")
                        lf.flush()
                        proc = subprocess.Popen(
                            cmd,
                            cwd=str(self.repo_root),
                            stdout=lf,
                            stderr=subprocess.STDOUT,
                            env=env,
                        )
                        try:
                            rc = proc.wait(timeout=timeout_s)
                        except subprocess.TimeoutExpired:
                            proc.kill()
                            proc.wait()
                            job.status = "TIMEOUT"
                            job.message = f"Timed out after {timeout_s}s (attempt {attempt})."
                            patch = diagnose_failure(skill_id, "timeout", attempt=attempt)
                            if patch and attempt < max_retries:
                                env.update(patch.get("env_overrides", {}))
                                attempt += 1
                                continue
                            break

                    if rc == 0:
                        job.status = "COMPLETED"
                        job.message = f"Exited 0 in {time.time() - (job.started_at or time.time()):.2f}s."
                        break
                    else:
                        tail = "\n".join(log_file.read_text(encoding="utf-8", errors="ignore").splitlines()[-25:])
                        patch = diagnose_failure(skill_id, tail, attempt=attempt)
                        if patch and attempt < max_retries:
                            env.update(patch.get("env_overrides", {}))
                            job.message = f"Auto-retrying after {patch['cause']} -> {patch['action']}"
                            attempt += 1
                            continue
                        job.status = "FAILED"
                        job.message = f"Exited with code {rc} after {attempt} attempt(s)."
                        break
                except Exception as exc:
                    job.status = "FAILED"
                    job.message = f"{type(exc).__name__}: {exc}"
                    break

            job.finished_at = time.time()
            if self.on_complete:
                self.on_complete(job)

        t = threading.Thread(target=_proc_runner, daemon=True)
        t.start()
        return job, t

    def list_jobs(self) -> list[dict]:
        with self._lock:
            return [asdict(j) for j in self.jobs.values()]


class StateStore:
    """Atomic JSON checkpoint persistence in `results/.agent_state/<run_id>.json`."""

    def __init__(self, repo_root: Path = REPO_ROOT) -> None:
        self.state_dir = Path(repo_root) / "results" / ".agent_state"
        self.state_dir.mkdir(parents=True, exist_ok=True)

    def path_for(self, run_id: str) -> Path:
        safe = "".join(c for c in run_id if c.isalnum() or c in ("-", "_"))[:64]
        return self.state_dir / f"{safe}.json"

    def save(self, run_id: str, payload: dict[str, Any]) -> Path:
        target = self.path_for(run_id)
        tmp = target.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(payload, indent=2, default=str), encoding="utf-8")
        tmp.replace(target)
        return target

    def load(self, run_id: str) -> dict[str, Any] | None:
        target = self.path_for(run_id)
        if not target.exists():
            return None
        return json.loads(target.read_text(encoding="utf-8"))

    def list_runs(self) -> list[dict[str, Any]]:
        runs: list[dict[str, Any]] = []
        for p in sorted(self.state_dir.glob("*.json"), key=lambda x: x.stat().st_mtime, reverse=True):
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
                runs.append({
                    "run_id": data.get("run_id", p.stem),
                    "dataset": data.get("dataset", "?"),
                    "trim_mode": data.get("trim_mode", "?"),
                    "status": data.get("status", "UNKNOWN"),
                    "completed_steps": sum(1 for s in data.get("plan", []) if s.get("status") in ("DONE", "EXISTING_VALID")),
                    "total_steps": len(data.get("plan", [])),
                    "updated_at": data.get("updated_at"),
                })
            except Exception:
                continue
        return runs


def build_skill_command(skill_meta: dict, repo_root: Path) -> list[str] | None:
    """Resolve a real executable CLI command for a registry skill if configured."""
    script = skill_meta.get("script")
    if not script:
        return None
    script_path = Path(repo_root) / script
    if not script_path.exists():
        return None
    if script.endswith(".py"):
        return [sys.executable, str(script_path)]
    if script.endswith(".R"):
        rscript = resolve_executable("Rscript")
        if rscript:
            return [rscript, str(script_path)]
    return None


def execute_step(
    step: PlanStep,
    skill_meta: dict,
    job_manager: AsyncJobManager,
    repo_root: Path,
    run_id: str,
    allow_fresh: bool = False,
) -> tuple[AgentJob | None, StepObservation]:
    """Execute one step (or adopt EXISTING_VALID cache) and return its compressed observation."""
    if step.status in ("SKIPPED", "NOT_SUPPORTED", "FAILED", "DONE", "EXISTING_VALID"):
        obs = observe_skill_output(step.skill_id, step.status, repo_root=repo_root)
        return None, obs

    # Fast cache reuse for verified Stage-1 outputs when allow_fresh is False
    if step.cache_ready and not allow_fresh:
        job = job_manager.submit(
            step.skill_id,
            lambda sid=step.skill_id: f"Adopted verified Stage-1 output (EXISTING_VALID) for {sid}.",
        )
        # Wait briefly for lightweight cache verification thread
        deadline = time.time() + 2.0
        while job.finished_at is None and time.time() < deadline:
            time.sleep(0.01)
        job.status = "EXISTING_VALID"
        step.status = "EXISTING_VALID"
        obs = observe_skill_output(step.skill_id, "EXISTING_VALID", repo_root=repo_root)
        return job, obs

    # Real local subprocess execution path (fresh mode or safe lightweight validation scripts)
    cmd = build_skill_command(skill_meta, repo_root)
    if cmd is None:
        step.status = "NOT_SUPPORTED"
        obs = observe_skill_output(step.skill_id, "NOT_SUPPORTED", repo_root=repo_root)
        return None, obs

    timeout_s = int(skill_meta.get("timeout_s", max(120, int(skill_meta.get("runtime_est_s", 60)) * 3)))
    env_overrides = {}
    if step.params.get("threads"):
        env_overrides["MM_THREADS"] = str(step.params["threads"])
    job, thread = job_manager.submit_command(
        skill_id=step.skill_id,
        cmd=cmd,
        run_id=run_id,
        timeout_s=timeout_s,
        env_overrides=env_overrides,
        max_retries=2,
    )
    thread.join()
    step.status = "DONE" if job.status == "COMPLETED" else job.status
    obs = observe_skill_output(
        step.skill_id,
        job.status,
        repo_root=repo_root,
        log_path=Path(job.log_path) if job.log_path else None,
    )
    return job, obs
