# KING and cohort overlap

## P130 · ROSMAP and NACC

[Shade et al.](https://doi.org/10.1038/s41588-024-01939-9) report in Methods, Participants, ROSMAP that KING 2.2.7 identified people with both genotype and neuropathology data in both cohorts. The authors preferred the NACC record for those people. They give no numeric cutoff or exact overlap count. [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/#Tab1) gives analysis totals of 5,940 NACC, 1,183 ROSMAP and 681 ACT participants. Those totals cannot identify who was removed.

The [supplementary methods, PDF page 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549054.1/41588_2024_1939_MOESM1_ESM.pdf#page=3) describe separate quality control for each data source. After imputation the authors used KING `--duplicate`, then restricted the sample to people with autopsy data.

### What the released scripts establish

The [cited code repository](https://doi.org/10.5281/zenodo.11089995) provides [v0.11](https://doi.org/10.5281/zenodo.11090130) at commit `511a3848ce6fa58d4794496216703341fdde3236`. The Zenodo ZIP has SHA-256 `5995ae4b0997e04da92474023d2b42b63546351b1d8d889875e97e8219ad67d9`.

1. [ROSMAP step 05](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/rosmap/05_remove_adc_dups.sh#L5-L27) merges ROSMAP samples that passed quality control with `adc_np` and runs KING `--duplicate`. A comment says no duplicates were found. The script then runs a separate `--ibdseg --degree 2` check. Degree 2 does not define the paper's duplicate criterion.
2. [ROSMAP step 10](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/rosmap/10_rosmap_adc_related.R#L5-L12) copies every `FID2 ID2` pair from `rosmap_adc.kin0` to `rosmap_adc_related.txt`. It checks neither cohort nor relationship type. The [merge order](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/merge_plink_filesets.py#L167-L169) does not establish that the second person always belongs to ROSMAP. No other released script names that output file.

The release leaves the discrepancy between the comment and the paper unresolved. It does not establish that anyone used the second IDs for exclusions. Apply the NACC preference only to confirmed records of the same person.

### Separate decisions within ADC

The [ADC workflow](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01_remove_dup_iids.sh#L14-L51) measures missingness for both members of KING duplicate pairs. [Step 01a](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01a_dup_list.R#L53-L106) sorts by pair and increasing missingness. It flags both records when birth year and month fail to match. For matching pairs it flags subsequent records with `NPFORMVER` present and the first record with it missing. [Step 01b](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01b_dup_naccid_list.R#L7-L19) separately flags repeated normalized identifiers.

## Other KING studies

- [P168, Genotyping and imputation](https://doi.org/10.1038/s41588-026-02697-6) reports ten probable identical-twin pairs and one removal per pair. The lowest-coverage rule appears in a separate exome analysis.
- [R042](https://doi.org/10.1038/s41586-026-10532-5), [Supplementary Note 3, PDF page 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM1_ESM.pdf#page=4), describes KING 2.2.7 screening for duplicates and monozygotic twins in the Estonian Biobank. One sample per duplicate pair was removed.

Neither KING passage specifies which member to retain.
