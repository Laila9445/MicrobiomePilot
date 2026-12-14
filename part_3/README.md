# MicrobiomePilot — Member 3: Deblur, Taxonomy, and Statistical Analysis



This directory contains Member 3's implementation of the microbiome analysis workflow, including Deblur feature inference, SILVA taxonomy assignment, diversity analysis, differential abundance analysis, and cross-method integration.



## Project structure



- `deblur/` — Deblur preparation and execution scripts.

- `silva/` — SILVA taxonomy assignment.

- `ancombc2/` — ANCOM-BC2 differential abundance and model comparison.

- `maaslin2/` — MaAsLin2 differential abundance and center-sensitivity workflows.

- `integration/` — Statistical method comparison.

- `visualization/` — Quality-control, taxonomy, and diversity visualizations.

- `common/` — Shared helper scripts.

- `tests/` — Synthetic unit tests.

- `environment/` — Environment specifications and setup instructions.



## Important analysis decisions



- Deblur features are referred to as Deblur ESVs, not DADA2 ASVs.

- Feature identifiers are preserved across abundance and representative-sequence outputs.

- ANCOM-BC2 and MaAsLin2 retain their native results and use separate harmonized summaries for method comparison.

- Their effect-size estimates are not assumed to be directly interchangeable.

- Center-adjusted and unadjusted models are evaluated separately to investigate potential confounding and model sensitivity.

- Input files are treated as read-only. Generated outputs are written to the configured output directory.



## Required inputs



The workflow expects input files in repository-level directories configured in `config.yaml` and `config_deblur_full.yaml`.



Expected inputs include:



- A trimmed FASTQ manifest under `quality control/`.

- Sample metadata at `data/sample_metadata.csv`.

- SILVA reference databases under `references/`.

- Mock-community reference inputs under `mock data/`, when applicable.



The metadata and sequencing-derived inputs are not included in this code-only package. Users must obtain authorized access to the required study data and reference databases separately.



The metadata export helper is available at `part_3/common/export_metadata.py`.



## Running the workflow



Run commands from the repository root.



### 1. Prepare Deblur inputs



```powershell

python part_3/deblur/prepare_deblur.py --config part_3/config.yaml --dataset cohort_70 --mode forward --limit 3

```



Inspect the preparation outputs before running the full workflow.



### 2. Run Deblur



The configured default trim length is 230 bases. Deblur and its compatible software environment must be installed separately.



```powershell

python part_3/deblur/run_deblur.py --config part_3/config.yaml --dataset cohort_70 --mode forward --trim-length 230 --pilot

```



### 3. Assign taxonomy



The SILVA taxonomy workflow is implemented in `part_3/silva/run_silva.R`.



### 4. Differential abundance



The statistical workflows are implemented in:



- `part_3/ancombc2/run_ancombc2.R`

- `part_3/maaslin2/run_maaslin2.R`

- `part_3/maaslin2/run_maaslin2_center_sensitivity.R`



Use the appropriate count table and authorized sample metadata.



### 5. Integration and visualization



The integration and visualization scripts are available in:



- `part_3/integration/`

- `part_3/visualization/`



Consult the individual scripts and configuration files for their required arguments.



## Analysis and validation status



The project includes completed full-cohort Deblur processing, SILVA taxonomy assignment, diversity analyses, ANCOM-BC2 and MaAsLin2 analyses, center-sensitivity analyses, and statistical method comparisons.



Interpretation should account for sample size, model assumptions, multiple-testing correction, center effects, and differences between statistical methods.



Exploratory findings should not be interpreted as establishing clinical or causal conclusions. Statistical signals that do not remain significant after adjustment should not be described as robust findings.



## Software environments



Environment specifications are provided under `part_3/environment/`.



Deblur requires a compatible legacy software stack. The workflow checks for the expected executable and command options; it does not silently install or emulate Deblur.



Refer to the environment files and setup scripts for dependency requirements.



## Data protection



Study metadata, participant-level information, raw sequencing data, and sample-level derived outputs are not distributed with this code package.



Only data explicitly authorized for public release should be added to the repository.
