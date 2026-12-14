# ANCOM-BC2 differential abundance

Input is the unrarefied integer Deblur feature-count table and sample metadata.
The script matches sample IDs explicitly, uses Control as the reference group,
and keeps the ANCOM-BC2 native result object/tables. The requested prevalence
filter is applied by ANCOM-BC2 (`prv_cut`); its effect is recorded.

The primary group design is `group` only. Age and sex are not silently added:
their use must be agreed with the team and justified in the analysis plan.
ANCOM-BC2's Dunnett-type comparisons are used for each disease group versus
Control; the global test is retained separately. Do not equate its LFC to
MaAsLin2's regression coefficient.
