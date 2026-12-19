# MicrobiomePilot — Member 4: UNOISE3

This folder contains an independent paired-end 16S denoising component. It does not modify `part_3/`.

## Requirements
- Ubuntu/Linux
- Python 3.6+
- VSEARCH 2.7.1+ with `--fastq_mergepairs`, `--fastq_filter`, `--derep_fulllength`, `--sortbysize`, `--cluster_unoise`, `--uchime3_denovo`, and `--usearch_global`
- No Python packages are required (standard library only).

## Run from the MicrobiomePilot repository root

First run a one-sample smoke test:

```bash
python3 part_4/unoise3/run_unoise3.py --dataset pilot --limit 1
```

If that succeeds, run the complete pilot cohort (manifest rows with `included_in_pilot=Yes`):

```bash
python3 part_4/unoise3/run_unoise3.py --dataset pilot
```

The full 70-sample cohort can be run after the pilot has been checked:

```bash
python3 part_4/unoise3/run_unoise3.py --dataset cohort_70
```

If a previous run directory exists, add `--force` only when you intentionally want to replace that run's outputs.

## Outputs
`part_4/results/<dataset>/` contains:
- `zotus_no_chimeras.fasta`: representative non-chimeric ZOTU sequences
- `zotu_table.tsv`: sample-by-ZOTU abundance table (VSEARCH classic OTU table layout)
- `read_tracking.csv`: per-sample input pairs, merged reads, and filtered reads
- `run_summary.json`: run settings and summary counts
- `uchime3_report.tsv` and `chimeras.fasta`
- `logs/`: command logs
- `work/`: intermediate files

## Method
1. Merge each sample's paired R1/R2 reads.
2. Filter merged reads using maximum expected errors (`--fastq_maxee`, default 1.0).
3. Add a sample annotation to each FASTA header and combine filtered reads across selected samples.
4. Dereplicate and sort by abundance.
5. Run VSEARCH's UNOISE3 implementation (`--cluster_unoise`, default `minsize=8`, `unoise_alpha=2.0`).
6. Run the separate UCHIME3 de novo chimera-removal step.
7. Map all filtered reads to the non-chimeric ZOTUs at the configured identity (default 0.97) and write the abundance table.

## Important scientific notes
- VSEARCH calls its UNOISE3 command `--cluster_unoise`; unlike USEARCH's integrated UNOISE3 command, VSEARCH requires a separate `--uchime3_denovo` step.
- The defaults in this component are explicit, reproducible starting parameters, not claims that the project supervisor/team has approved them. Confirm `maxee`, `minsize`, `unoise_alpha`, and mapping identity with the team before treating the results as final.
- `--id 0.97` is used for read-to-ZOTU abundance mapping so reads corrected into a denoised centroid can be counted. It is not a 97% OTU clustering step.
- Run the one-sample smoke test first. Inspect merge rates in `read_tracking.csv`, logs, and resulting ZOTU counts before scaling to all 24 pilot samples or 70 cohort samples.
- Do not include the mock community as a patient sample. This script selects only rows from the cohort manifest.
- The script reads paths from `quality control/trimmed_fastq_manifest.csv` and does not rename or alter source FASTQ files.

## Citation
Rognes T, Flouri T, Nichols B, Quince C, Mahé F (2016). VSEARCH: a versatile open source tool for metagenomics. PeerJ 4:e2584. https://doi.org/10.7717/peerj.2584
