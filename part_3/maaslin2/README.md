# MaAsLin2 differential abundance

Uses the same matched cohort and group labels as the ANCOM-BC2 component.
The supplied defaults are TSS normalization, LOG transformation, LM, 10%
prevalence, and BH correction. These are MaAsLin2-specific settings and do not
make its coefficients numerically equivalent to ANCOM-BC2 LFCs.

Original feature IDs are mapped to safe aliases internally and restored in a
separate mapping file. The native `all_results.tsv` is preserved.
