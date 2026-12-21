# cohort_70 differential abundance report (21 December 2026)

Contrast: pooled IBD (50) vs Control (20), unadjusted, 10% prevalence filter.
Code base: GitHub `main` at 7dc0929.

## 1. Headline
- **30 of the 48 grid combinations are done:** all four sequence methods with GTDB, plus Deblur with SILVA.
- **One feature is significant in 3 methods:** Mothur Otu0107, *Anthropogastromicrobium aceti*, lower in IBD (DESeq2, LinDA, MaAsLin2). LinDA also flags this species in Deblur and UNOISE3. DADA2 shows no hit for it.
- No other feature is significant in more than one method within a pipeline.

## 2. Significant features (q < 0.05)

| Method | DADA2 | Mothur | Deblur | UNOISE3 |
|---|---|---|---|---|
| ALDEx2 (Wilcoxon BH) | 0 of 266 | 0 of 362 | 0 of 321 | 0 of 607 |
| ANCOM-BC2 (passed sensitivity) | 0 of 178 | 0 of 239 | 0 of 225 | 0 of 426 |
| ANCOM-BC2 (without that filter) | 18 of 178 | 15 of 239 | 27 of 225 | 46 of 426 |
| DESeq2 | 1 of 266 | 12 of 362 | 0 of 321 | 6 of 607 |
| LinDA | 0 of 266 | 1 of 362 | 1 of 321 | 1 of 607 |
| MaAsLin2 | 0 of 239 | 1 of 332 | 0 of 296 | 0 of 559 |

Treat very large DESeq2 fold changes (log2FC above 20, seen in DADA2 and Mothur) as likely artefacts of sparse counts until checked.

## 3. LEfSe
LEfSe ran for all four methods with GTDB and for Deblur with SILVA. It has no multiple-testing correction, so treat it as exploratory.

## 4. What was fixed
`part_3/aldex2/01_aldex2_pipeline.R` could not run as committed:
1. `sink()` was given a file name for the message stream, which R rejects. It now uses a file connection.
2. `aldex.clr()` was called with `conditions =`. The argument is `conds =`.

Apply with `git apply aldex2_fix.patch`.

## 5. ANCOM-BC2 counting rule
`workflow/differential_abundance.py` now counts only hits that pass the sensitivity check. It counts an ALDEx2 feature if either Wilcoxon or Welch passes.

## 6. Finish the SILVA combinations
Put the two SILVA v138.2 DADA2 reference files in `data/silva/dada2/` inside the repo folder (ignored by Git), then run from the repo folder:

    python scripts/run_da.py --denoisers DADA2 Mothur UNOISE3 --drive .

## 7. Still not done
- DADA2, Mothur and UNOISE3 with SILVA (18 combinations)
- Age, sex and centre adjusted models, and CD / UC subtype contrasts
- Genus-level tier and cross-pipeline concordance statistics
- mock_12 benchmark, the four-area benchmark figures and notebook execution

## 8. Software used here (Linux)
R 4.5.3, DESeq2 1.50.2, ALDEx2 1.42.0, ANCOMBC 2.14.0, Maaslin2 1.22.0, LinDA 0.2.0, lefser 1.20.2. Your Windows versions may differ.
