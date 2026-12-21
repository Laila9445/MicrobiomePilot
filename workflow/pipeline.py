"""Top-Level Stage 1 Pipeline Orchestrator (Plugs into Notebook, Stage 2 App & Stage 3 Agent)."""
from __future__ import annotations

import sys

from . import (
    benchmarking,
    compatibility,
    config,
    differential_abundance,
    input_validation,
    qc_manager,
    reporting,
    sequence_processing,
    taxonomy,
)


def run_stage1_pipeline(force: bool = False) -> dict:
    """Execute or reuse cached outputs across every Stage 1 module end to end."""
    config.ensure_dirs()
    env = compatibility.save_environment_snapshot()
    r_iv = input_validation.run(force=force)
    r_qc = qc_manager.run(force=force)
    r_seq = sequence_processing.run(force=force)
    r_tax = taxonomy.run(force=force)
    r_da = differential_abundance.run(force=force)
    bench = benchmarking.run_all()
    rep = reporting.run()
    return {
        "environment": env,
        "input_validation": r_iv.status,
        "qc_steps": [(x.step, x.status) for x in r_qc],
        "sequence_steps": [(x.step, x.status) for x in r_seq],
        "taxonomy_steps": [(x.step, x.status) for x in r_tax],
        "da_steps_total": len(r_da),
        "da_steps_failed": [x.step for x in r_da if x.status == "FAILED"],
        "benchmark": bench["area_d"],
        "report": rep,
    }


if __name__ == "__main__":
    summary = run_stage1_pipeline(force="--force" in sys.argv)
    print("Stage 1 pipeline completed:", summary["benchmark"])
