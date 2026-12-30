<#
.SYNOPSIS
    Native Windows PowerShell launcher for MicrobiomePilot Stage 1 deliverables.
.DESCRIPTION
    Provides Windows-native execution commands (no WSL2/Docker required) per
    Project Brief v2 Section 12.6. Runs guardrail tests, builds final DA and
    benchmark plots, regenerates MD/HTML/PDF reports, and optionally executes
    the benchmark notebook.
.EXAMPLE
    .\scripts\run_stage1.ps1
    .\scripts\run_stage1.ps1 -RunNotebook
#>
param(
    [switch]$RunNotebook,
    [string]$PythonExe = "python"
)

$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSScriptRoot
Push-Location $RepoRoot

try {
    Write-Host "=== MicrobiomePilot Stage 1 (Windows Native) ===" -ForegroundColor Cyan

    Write-Host "`n[1/4] Running negative/guardrail validation tests..." -ForegroundColor Yellow
    & $PythonExe tests/test_input_guardrails.py

    Write-Host "`n[2/4] Scoring Mock-12 taxonomy accuracy (SILVA v138.2 & GTDB r232)..." -ForegroundColor Yellow
    & $PythonExe scripts/score_mock12_taxonomy_accuracy.py

    Write-Host "`n[3/4] Generating DA & benchmark figures (da_01..da_08, bench_01..bench_02)..." -ForegroundColor Yellow
    & $PythonExe scripts/generate_final_da_and_benchmark_plots.py

    Write-Host "`n[4/4] Rebuilding compatibility registry and final reports (MD/HTML/PDF)..." -ForegroundColor Yellow
    & $PythonExe scripts/build_final_reports.py
    & $PythonExe scripts/build_final_pdf_report.py

    if ($RunNotebook) {
        Write-Host "`n[Bonus] Executing MicrobiomeMultiverse_Benchmark.ipynb..." -ForegroundColor Yellow
        & $PythonExe -m jupyter nbconvert --to notebook --execute --inplace MicrobiomeMultiverse_Benchmark.ipynb --ExecutePreprocessor.timeout=120
    }

    Write-Host "`nStage 1 report & verification workflow completed successfully." -ForegroundColor Green
}
finally {
    Pop-Location
}
