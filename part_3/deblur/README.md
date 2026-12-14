# Deblur sequence processing

Deblur is run on one sequence per read record. This implementation prepares
single-end FASTA inputs from either R1 (`forward`) or VSEARCH-merged pairs
(`merged`). It does not alter the QC FASTQs.

## Read-mode caveats

- `forward`: uses R1; all records must be compatible with the selected
  fixed trim length.
- `merged`: uses VSEARCH `--fastq_mergepairs`; inspect merge rates and merged
  length distribution before selecting Deblur `-t`.
- Do not assume that 230 + 180 bp and an estimated amplicon length guarantee
  successful merging. Actual overlap and merge diagnostics are required.

The current preparation script writes QIIME-1-compatible sample-prefixed FASTA
headers (`sample_id_readnumber`). Confirm the exact accepted header convention
against the installed `deblur workflow --help` and a 3-sample pilot.

## Deblur run

The wrapper checks that `deblur` exists and invokes the installed executable.
Deblur CLI options differ between standalone Deblur and QIIME 2 wrappers; this
wrapper targets the standalone `deblur workflow` interface. It deliberately
does not supply an undocumented positive-filter database. Inspect `--help`
and the resulting output files before accepting a run.

`all.biom` is retained as the unfiltered-by-positive-reference main output only
if the installed standalone workflow produces it. Never silently substitute
`reference-hit.biom` for `all.biom`.
