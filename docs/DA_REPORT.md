# cohort_70 differential abundance report (21 December 2026)

Contrast: pooled IBD (50) vs Control (20), unadjusted, 10% prevalence filter.
Code base: GitHub `main` at dbcfc93 (PR #4) plus the ALDEx2 fix below.

## 1. Headline
- **Deblur and UNOISE3 are complete** for all 5 count-based methods.
- **18 of the 48 grid combinations** are covered (15 count-method and 3 LEfSe).
- **No single feature is significant in 3 or more methods.** Do not report a robust feature-level biomarker from these runs.
- **DADA2 and Mothur were not run on real data.** Their tables are only on your Drive.

## 2. Significant features (q < 0.05)

| Method | Deblur: tested / significant | UNOISE3: tested / significant |
|---|---|---|
| ALDEx2 (Wilcoxon BH) | 321 / 0 | 607 / 0 |
| ANCOM-BC2 (passed sensitivity check) | 225 / 0 | 426 / 0 |
| ANCOM-BC2 (without that filter) | 225 / 27 (23 up in IBD, 4 up in Control) | 426 / 46 (32 up in IBD, 14 up in Control) |
| DESeq2 | 321 / 0 | 607 / 6 (all up in IBD) |
| LinDA | 321 / 1 (down in IBD) | 607 / 1 (down in IBD) |
| MaAsLin2 | 296 / 0 | 559 / 0 |

Tested counts differ because each tool applies its own filtering.

### What can be said
- **LinDA, both pipelines:** *Anthropogastromicrobium aceti* (GTDB name) is lower in IBD (q = 0.024 Deblur, 0.048 UNOISE3). One method only, so treat it as a candidate.
- **DESeq2, UNOISE3:** hits include *Acidaminococcus intestini*, *Citrobacter_D*, *Fusobacterium* (2 ZOTUs) and *Enterocloster* (2 ZOTUs).
  - Treat large fold changes with caution. Zotu_59 (log2FC 22.7) is present in only 1 control and 6 IBD samples.
- **ANCOM-BC2 hits without the sensitivity filter** are not robust: none of them passed it.

## 3. LEfSe (exploratory: no multiple-testing correction)

| Combination | Clades with LDA of at least 2 | Higher in IBD | Higher in Control |
|---|---|---|---|
| Deblur x SILVA | 19 | 8 | 11 |
| Deblur x GTDB | 21 | 13 | 8 |
| UNOISE3 x GTDB | 19 | 8 | 11 |

Clades include several ranks of the same lineage, so they are not independent findings. Example: *Akkermansia* (Deblur x SILVA) is higher in Control (mean relative abundance 2.0% vs 1.0%).

## 4. What was fixed
`part_3/aldex2/01_aldex2_pipeline.R` could not run as committed:
1. `sink()` was given a file name for the message stream, which R rejects. It now uses a file connection.
2. `aldex.clr()` was called with `conditions =`. The argument is `conds =`.

Apply with `git apply aldex2_fix.patch`.

## 5. Issue to fix in `workflow/differential_abundance.py`
In the `ANCOM-BC2` branch of `parse_native_count_da`, `significant` uses `diff_`, which ignores the sensitivity check. It would report 27 and 46 hits here. Change

    "significant": df[f"diff_{col_suf}"].astype(bool),

to

    "significant": df[f"diff_robust_{col_suf}"].astype(bool),

Also note that the engine counts an ALDEx2 feature if **either** Wilcoxon or Welch passes. State that rule in the methods, or use one test.

## 6. Finish DADA2 and Mothur (Windows PowerShell, from the repo folder)
Copy `scripts/run_da.py` into the repo, apply the patch, then:

    python scripts/run_da.py --denoisers DADA2 Mothur --drive "G:\My Drive\MicrobiomePilot"
    python scripts/run_da.py --denoisers UNOISE3 --drive "G:\My Drive\MicrobiomePilot"

The second command adds UNOISE3 x SILVA. Add `--rscript "C:\path\to\Rscript.exe"` if R is not on PATH. BLAST+ must be on PATH for GTDB. LinDA installs from `part_4/LinDA_source`.

The DADA2 and Mothur file conversion was tested with stand-in files built from the Deblur and UNOISE3 data. Your real Drive files have not been tested.

## 7. Still not done
- DADA2 (12 combinations), Mothur (12), UNOISE3 x SILVA (6)
- Age, sex and centre adjusted models, and CD / UC subtype contrasts
- Genus-level tier and cross-pipeline concordance statistics
- mock_12 benchmark, the four-area benchmark figures and notebook execution

The mock_12 numbers and `task-305` from your message are not in the GitHub repo, so they were not checked.

## 8. Software used here (Linux)
R 4.5.3, DESeq2 1.50.2, ALDEx2 1.42.0, ANCOMBC 2.14.0, Maaslin2 1.22.0, LinDA 0.2.0, lefser 1.20.2. Your Windows versions may differ, so small numerical differences are possible.
