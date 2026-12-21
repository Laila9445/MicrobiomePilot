# MicrobiomePilot — Personal Project Handover

## 1. Project objective

Investigate how valid sequence-processing, taxonomy, and differential-abundance choices affect the identification of disease-associated bacterial features in an IBD 16S rRNA dataset.

The current primary comparison is:

- Sequence processing: DADA2 versus Mothur
- Differential abundance: ALDEx2 versus ANCOM-BC2
- Taxonomy reference: SILVA v138.2

This is the planned comparison, not a claim that a complete integrated benchmark or final biomarker comparison has been produced.

## 2. Teammate-provided data and work

The following Drive contents are reported by the project owner. They have not been independently inventoried from this session:

- 70 patient samples: 50 IBD (32 Crohn's disease and 18 ulcerative colitis) and 20 non-IBD controls.
- 140 raw paired-end FASTQ files.
- A Mock-12 dataset with 27 known bacterial strains.
- SILVA v138.2 reference files.
- Clinical metadata and sample manifests.
- Completed Stage 1 quality control and trimming, with QC reports, figures, and pipeline documentation.
- 142 trimmed FASTQ files, reported as patient and Mock-12 reads.

The local project contains 140 trimmed patient FASTQ files and does not contain the Mock-12 reads. The trimmed reads were obtained from the teammate's shared Drive; avoid uploading a second copy without first comparing the Drive contents.

## 3. Personal work completed locally

### DADA2 — cohort_70 processing completed

The local results under `results/sequence_processing/dada2/` include:

- Denoised forward and reverse reads and dereplication checkpoints.
- Forward and reverse error-learning models and diagnostic plots.
- Merged paired reads, sequence tables, and chimera-filtered sequence table.
- Representative sequences, feature abundance table, and ASV mapping.
- Read tracking, processing statistics, execution status, and method metadata.

The saved execution status reports success and 12 of 12 expected files valid. The recorded run metadata reports:

- 70 samples.
- 2,575,317 input reads; 2,486,115 merged reads; 2,336,207 non-chimeric reads.
- 6,693 initial ASVs and 3,605 final ASVs.
- R 4.6.2, DADA2 1.42.0, and Biostrings 2.82.0.
- Previously trimmed paired-end input, no additional filtering, non-pooled inference, minimum merge overlap 20, maximum mismatches 0, and consensus chimera removal.

These are values recorded with the existing results; the workflow was not rerun for this handover.

### Mothur — cohort_70 final outputs completed

The local results under `results/sequence_processing/mothur/` include the final abundance/shared table, representative sequences and count table, OTU membership list, post-chimera FASTA and count table, screening-retention summary, representative-sequence summary, and intermediate processing files.

Read-only checks of the existing final outputs found:

- 70 samples.
- 2,217,000 total abundance counts in the final shared table.
- 2,772 OTUs and 2,772 representative sequences.
- A 70-row sample screening-retention summary.

The reported workflow used Mothur v1.48.6: `make.contigs`, `screen.seqs`, `unique.seqs`, `pre.cluster(diffs=2)`, `chimera.vsearch(dereplicate=t)`, `cluster(method=dgc, cutoff=0.03)`, `make.shared`, and `get.oturep(method=abundance)`. The results are present and count-consistent; the version and commands are supplied run details because no Mothur execution script or log was found locally.

## 4. Differential-abundance work

### ALDEx2 — script prepared; execution not verified

The ALDEx2 pipeline script is in `part_3/aldex2/01_aldex2_pipeline.R` in this repository branch. It supports feature-count inputs and optional post-analysis taxonomy annotation. The script is present, but no ALDEx2 result files were found in the local project or added to this branch. Therefore, this handover records script preparation, not a completed ALDEx2 analysis.

### LEfSe — script prepared; execution not verified

The LEfSe script is in `part_3/lefse/LEfSe.R` in this repository branch. It performs taxonomy-dependent clade analysis using relative abundance. The script is present, but no LEfSe result files were found in the local project or added to this branch. Therefore, this handover records script preparation, not a completed LEfSe analysis.

If ALDEx2 or LEfSe outputs were produced elsewhere, add their run logs, software versions, input provenance, and results to the approved Drive location before describing those analyses as executed.

## 5. GitHub contents and data separation

The `microbiome-multiverse` branch contains source code, configuration-path updates, documentation, and the 48-row compatibility registry. It does not contain the local DADA2 or Mothur result folders, local manifest, or local FASTQ files. The compatibility registry marks all combinations `not_assessed`; no unsupported combination is asserted without evidence.

The existing GitHub `main` branch already contains some research data, including trimmed FASTQ files and sample metadata. This handover branch inherits the existing repository contents but adds no new biological data. Confirm access permissions and sharing authorization before adding any further data.

## 6. Drive handoff

The owner plans to transfer the local `results/sequence_processing/` folder to the teammate's shared Drive. It contains 262 files totaling 2,419,185,209 bytes (about 2.25 GiB), including both DADA2 and Mothur results and intermediate files. Preserve its folder structure; compare against Drive before upload and do not overwrite existing files without approval.

The local patient trimmed FASTQ files came from the teammate's Drive. Do not upload them again unless a file-by-file comparison identifies missing or changed files. The local cohort manifest should also be compared with the Drive and repository manifests before transferring.

## 7. Remaining work

1. Verify the Drive upload and record destination paths and checksums.
2. Obtain or confirm the approved cohort manifest, metadata, and SILVA v138.2 inputs for each run.
3. Confirm ALDEx2 and LEfSe execution status and preserve evidence if those analyses were run.
4. Validate DADA2/Mothur input and output compatibility with the chosen differential-abundance methods.
5. Run and document the primary DADA2-versus-Mothur and ALDEx2-versus-ANCOM-BC2 comparison only under the team's approved scientific plan.
6. Preserve method-specific parameters and native outputs; do not imply that the theoretical 48 combinations are all compatible or completed.
