# MicrobiomePilot — Microbiome Multiverse

This repository contains team implementations and evidence for a 16S rRNA microbiome workflow. The intended benchmark spans sequence processing (DADA2, Mothur, Deblur, UNOISE3), taxonomy (SILVA, GTDB), and differential abundance (ALDEx2, LEfSe, ANCOM-BC2, MaAsLin2, DESeq2, LinDA).

The theoretical 4 × 2 × 6 grid contains 48 combinations. It is not a claim that all combinations are compatible or have been run. See [`docs/compatibility-registry.csv`](docs/compatibility-registry.csv); combinations remain unassessed until their required inputs, feature-ID mapping, and method-specific assumptions are tested end to end.

## What is here now

| Area | Repository evidence | Status |
|---|---|---|
| Quality control and trimmed reads | `quality control/` contains the QC workflow, reports, manifest, and 140 trimmed FASTQ files. | Present; input-data sharing authorization and provenance are managed separately from code. |
| DADA2 | `part_3/dada2/run_dada2.R` was added on this branch. The local project has completed cohort_70 results, but those results are not part of this repository branch. | Script present; not run or validated in this checkout. |
| Mothur | No Mothur execution script is present in this repository. Completed cohort_70 results exist in the separate local project. | Results are not included here; obtain approved outputs from the team Drive. |
| Deblur | Preparation and runner scripts, environment files, and method documentation are under `part_3/`. The existing part-level README reports a completed full-cohort run. | Implementation present; result outputs are not tracked here, so completion cannot be independently checked from this repository tree. |
| UNOISE3 | `part_4/unoise3/` has a runner and documentation. `part_4/results/pilot/` includes a run summary, read tracking, ZOTU table, non-chimeric sequence FASTA, and chimera report. The summary identifies a 70-sample run labelled `pilot`, with 2,342,516 filtered reads and 1,361 post-chimera ZOTUs. | Outputs present for the pilot-labelled run; verify the intended cohort and provenance before treating it as a benchmark result. |
| SILVA | `part_3/silva/run_silva.R` and database instructions are present. The part-level README reports full-cohort taxonomy execution. | Script present; taxonomy result files are not tracked here. |
| GTDB | `part_4/gtdb/` contains classifier code, reference archives, and ZOTU-to-GTDB result tables. | Inputs and outputs present; re-run status is not inferred from file presence alone. |
| ALDEx2 and LEfSe | Their scripts were added on this branch under `part_3/aldex2/` and `part_3/lefse/`. | Scripts present; no result outputs in this repository. |
| ANCOM-BC2 and MaAsLin2 | Runner and comparison scripts are under `part_3/`. The part-level README reports analyses. | Scripts present; result outputs are not tracked here, so execution is not independently confirmed by this tree. |
| DESeq2 and LinDA | Runners and result tables are under `part_4/`; result folders include `sessionInfo.txt`. | Code and result files present. |
| Benchmarking | `part_3/integration/compare_methods.R` and visualization scripts are present. | Comparison code present; no consolidated benchmark result is tracked. |
| Local DADA2/Mothur outputs | The separate local project contains 21 DADA2 files and 241 Mothur files (about 2.25 GiB combined). | Preserve locally and transfer only to the approved Drive location. Do not add these generated outputs to Git. |

These statuses describe files and documentation available to the team; they are not claims of independent scientific validation.

## Repository layout

```text
quality control/       QC scripts, reports, manifest, trimmed reads
mock data/             Mock-community test inputs and expected references
original data/         Dataset workbook
part_3/
  dada2/               DADA2 runner added on this branch
  deblur/              Deblur preparation and execution
  silva/               SILVA assignment
  aldex2/ lefse/       Differential-abundance runners added on this branch
  ancombc2/ maaslin2/  Differential-abundance runners and diagnostics
  integration/         Cross-method comparison code
  environment/         R/Python environment definitions
part_4/
  unoise3/ gtdb/       UNOISE3 and GTDB workflows
  deseq2/ linda/       Differential-abundance methods
  results/             Existing UNOISE3, DESeq2, and LinDA result files
docs/                  Compatibility and reproducibility records
```

The existing `part_3/` and `part_4/` structure is retained; method scripts are not duplicated into a second pipeline tree.

## Inputs and privacy

The trimmed paired-end reads are already present in this repository under `quality control/trimmed_fastq/` and in the teammate's shared Drive according to the project owner. **Do not upload another copy to Drive without first comparing it with the existing files.** The current repository also tracks a sample metadata file and research-derived sequence outputs. The owner has confirmed that the currently public research files are authorized for public release; reassess that authorization before adding any new data.

The method configs refer to `mock data/mock_manifest.csv`, but that manifest is not present in the current tracked tree. Mock-read/reference files that are present should not be assumed to replace the missing manifest.

Large results, raw or trimmed biological data, participant-level metadata, reference databases, logs containing sample-level information, and credentials should not be added to Git by default. Existing tracked data are not removed by `.gitignore`. DADA2 and differential-abundance outputs from the new runners are written under `part_3/outputs/`, which is ignored by the existing `part_3/.gitignore`.

## Software and setup

- **DADA2, ALDEx2, LEfSe, SILVA, ANCOM-BC2, MaAsLin2, DESeq2, and LinDA:** R/Bioconductor dependencies; see `part_3/environment/`, `part_3/requirements.txt`, and the method documentation. The completed local DADA2 run records R 4.6.2 and DADA2 1.42.0; this is provenance for that run, not a tested version guarantee for this checkout.
- **Deblur:** use the isolated environment in `part_3/environment/deblur-environment.yml` (Python 3.8 and Deblur 1.1.1 are specified).
- **UNOISE3:** requires VSEARCH; see `part_4/unoise3/README.md` for required commands and method-specific parameters.
- **Mothur:** the reported local run used Mothur 1.48.6, but this repository has no Mothur runner or environment lockfile.
- **Taxonomy references:** SILVA and GTDB reference resources have separate licensing, release, and checksum requirements. Follow method documentation; do not assume one database format is interchangeable with another.

Use the existing environment files for each component rather than combining the legacy Deblur stack with newer R/Bioconductor dependencies without testing.

## Running workflows

Run commands from the repository root. Commands that write outputs may overwrite an existing analysis directory; inspect the target first and keep completed results safe.

### DADA2

The runner reads the cohort manifest at `quality control/trimmed_fastq_manifest.csv` and writes checkpoints and tables under ignored `part_3/outputs/dada2/`.

```powershell
Rscript part_3/dada2/run_dada2.R
```

The scientific defaults are retained from the existing local DADA2 pipeline. Do not rerun the completed cohort solely for repository preparation.

### Deblur, SILVA, and other methods

Consult the method-specific README/configuration before running. For example, Deblur preparation and pilot commands are documented in `part_3/README.md` and `part_3/deblur/README.md`; SILVA accepts explicit FASTA and output paths; UNOISE3 smoke-test and cohort commands are documented in `part_4/unoise3/README.md`. Mothur has no runner in this repository.

### Differential abundance

ALDEx2 and LEfSe scripts default to the DADA2 feature table under `part_3/outputs/dada2/` and the existing `part_4/sample_metadata.csv`. LEfSe expects SILVA output at `part_3/outputs/silva/taxonomy_silva.tsv`; run SILVA with that output directory or edit the input path after verifying the file. The ALDEx2 default does not require taxonomy; annotation is optional. Configure method, feature table, and taxonomy inputs deliberately for other sequence-processing outputs. No DA method's results are created by this documentation.

## Reproducibility and interpretation

Keep each method's native feature IDs, inputs, parameters, software versions, logs, and outputs. Do not treat different effect-size scales as interchangeable. Record explicit evidence for execution and distinguish completed, untested, and pending work. A script's presence or a result file's presence alone is not proof of a scientifically validated run.

See [`part_3/README.md`](part_3/README.md), [`part_4/unoise3/README.md`](part_4/unoise3/README.md), and [`docs/compatibility-registry.csv`](docs/compatibility-registry.csv) for component notes.

For the owner's stage-by-stage status and handoff checklist, see [`docs/PROJECT_HANDOVER.md`](docs/PROJECT_HANDOVER.md).