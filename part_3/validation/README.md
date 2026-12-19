# Deblur Execution and Validation Evidence

## Overview

This folder contains sanitized, aggregate execution evidence for the
Deblur full-cohort forward-mode run on `cohort_70`.

The evidence was derived from the run metadata, execution logs, and
post-run validation results. Sample identifiers, machine-specific paths,
and participant-level records have intentionally been excluded.

## Execution

| Property | Value |
|---|---|
| Method | Deblur |
| Feature type | Deblur_ESV |
| Dataset | cohort_70 |
| Mode | Forward |
| Run type | Full cohort |
| Status | COMPLETED |
| Return code | 0 |
| Samples | 70 |
| Trim length | 230 |
| Deblur version | 1.1.1 |
| Python version | 3.8.20 |
| Execution environment | Linux / Conda |

### Parameters

- Jobs to start: 4
- Threads per sample: 1
- Minimum reads: 10
- Minimum size: 2
- Mean error: 0.005
- Indel probability: 0.01
- Maximum indel: 3

## Aggregate results

| Output partition | Features | Reads |
|---|---:|---:|
| Complete | 1,816 | 1,547,220 |
| Reference-hit | 1,241 | 1,516,667 |
| Reference-non-hit | 575 | 30,553 |

The feature and read totals reconcile across the two partitions.

- Feature overlap: 0
- Missing features: 0
- Unexpected features: 0
- Samples with reference-non-hit reads: 65
- Samples without reference-non-hit reads: 5

The complete table retained all 70 samples. Samples with zero
reference-non-hit reads were omitted from the reference-non-hit
partition, as expected from the observed Deblur output.

## Validation and correction

The initial wrapper validator incorrectly required identical sample
IDs in every BIOM partition.

Deblur omitted samples with zero reference-non-hit counts, so this
assumption caused a validation error even though the partition outputs
were valid.

The validator was corrected to account for this behavior. The
corrected validation confirmed:

- No overlap between feature partitions.
- No missing or unexpected features.
- Valid per-sample count reconciliation.
- Successful corrected validation.

The original validator error and subsequent correction are retained
as part of the execution history. The original validator should not
be described as having passed.

## Generated output artifacts

The completed run generated these six primary artifacts:

| Artifact | Description |
|---|---|
| `all.biom` | Complete feature abundance table |
| `all.seqs.fa` | Complete representative sequences |
| `reference-hit.biom` | Reference-hit abundance table |
| `reference-hit.seqs.fa` | Reference-hit sequences |
| `reference-non-hit.biom` | Reference-non-hit abundance table |
| `reference-non-hit.seqs.fa` | Reference-non-hit sequences |

The generated BIOM and FASTA files are not included in this evidence
folder. They are reproducible outputs and are retained separately
from the lightweight validation record.

## Reproducibility and limitations

Deblur was executed in a Linux/Conda environment. This evidence does
not claim native Windows execution.

The execution summary records the parameters, software versions,
aggregate results, and validation outcome. Reproduction requires the
corresponding input data, compatible environment, and pipeline code.

## Evidence files

- `deblur_execution_summary.json`: structured run metadata.
- `deblur_validation_summary.tsv`: compact aggregate validation metrics.
