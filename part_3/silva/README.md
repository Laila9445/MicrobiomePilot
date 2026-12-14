# SILVA taxonomy

Uses DADA2's `assignTaxonomy` and `addSpecies` with the DADA2-formatted SILVA
138.2 training files. Download the two required files from Zenodo record
14169026 and verify their published MD5 checksums:

- genus training set: `1764e2a36b4500ccb1c7d5261948a414`
- species assignment set: `62fd939bd1aa9832d2089847f9f0b87d`

The genus file is `silva_nr99_v138.2_toGenus_trainset.fa.gz`; the species file is
`silva_v138.2_assignSpecies.fa.gz`.

Species assignments are exact-match additions, not a second naive-Bayes
classification. Keep feature IDs as the row key and preserve bootstrap values.
