# Results directory

This directory contains generated scientific outputs. Preserve the existing files; do not delete, regenerate, or overwrite completed results as part of GitHub preparation.

## Existing sequence-processing results

### DADA2

`sequence_processing/dada2/` contains the cohort_70 DADA2 feature table, representative sequences, read tracking and processing statistics, execution metadata/status, diagnostic plots, and RDS checkpoints. The execution status reports success. RDS checkpoints and the rest of the generated results are excluded from Git by the project `.gitignore`; retain and transfer them through the approved data-storage location when authorized.

### Mothur

`sequence_processing/mothur/` contains cohort_70 contig, screening, uniqueness, pre-clustering, chimera-removal, clustering, shared-table, representative-sequence, membership, summary, and sample-retention outputs. It also contains per-sample and other intermediate files. The final DGC outputs are the `.dgc.shared`, `.dgc.0.03.rep.fasta`, `.dgc.0.03.rep.count_table`, and `.dgc.list` files. The post-chimera FASTA/count table and summaries are also retained.

The project audit found 262 files under `sequence_processing/` (21 DADA2 and 241 Mothur), totaling 2,419,185,209 bytes (about 2.25 GiB). This includes large intermediates, not only final deliverables. If transferring the complete folder manually, preserve its directory structure and compare with the Drive destination first to avoid duplicates. Do not overwrite existing files without approval.

## Results not present locally

No Deblur, UNOISE3, taxonomy-classification, differential-abundance, or cross-method benchmarking outputs were found under this local `results/` folder. Do not infer execution from scripts or project plans.

## Storage policy

Generated scientific outputs belong in the approved project Drive, subject to data-sharing approval. They are intentionally ignored by Git. This README is intended to remain trackable as documentation; the result files themselves should not be staged or committed by default.
