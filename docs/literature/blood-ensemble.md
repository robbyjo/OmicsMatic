# Human blood cohort evidence

`blood-ensemble` reviews supplied human measurements from a single cohort.
[Baeten et al. (R019)](https://doi.org/10.1038/s41588-026-02752-2) used ArCH
v2.2.0 with Mutect2, LoFreq2 and VarDict. The first command audits the
numerical filters through cohort recurrence. The other two reproduce
downstream calculations on already curated measurements. **A retained row
is not a driver designation, a diagnosis or evidence of clinical validity.**

```sh
java -jar omicsmatic.jar blood-ensemble review --input evidence.tsv.gz --out review
java -jar omicsmatic.jar blood-ensemble bins --input grouped.tsv --out figure
java -jar omicsmatic.jar blood-ensemble growth --input pairs.tsv --out rates
```

Use a new output directory per run and a UTF-8 TSV with a header, optionally
gzip compressed. Use opaque nonmissing identifiers, fractions between 0 and
1 for all VAFs and probabilities, nonnegative integers for counts, and
`1` or `0` for flags. Only the explicitly optional fields accept `NA`.
Each run writes `summary.tsv` and a mode-specific table.

**SKIP3** means a required input is unavailable. Supply a readable file and
rerun in a new directory. **FAIL2** means the operation failed. Check the
terminal and, when present, `WARNINGS.md` and `analysis-status.json`. Correct
the header, units, identifiers or values before retrying. Review warnings on
successful runs too, particularly incomplete panel data and zero VAFs.

## Review supplied ensemble results

Use one row per unique sample and event. Supply the entire cohort before
running recurrence filters. Each sample must belong to exactly one subject.
Match the same event across serial samples and people with one `event_id`.
Keep source annotations consistent. Required columns are listed below.

| Columns | Meaning |
|---|---|
| `subject_id`, `sample_id`, `event_id` | Person, time-specific sample and event keys |
| `PONvafmean`, `PONvafstd` | Panel of normals mean fraction and nonnegative standard deviation |
| `ch_pd`, `synonymous` | Supplied integer annotation and flag for an exact synonymous-only consequence |
| `n.HGVSc`, `CosmicCount` | External support counts, each optionally `NA` |
| `recurrence_exception` | Supplied membership flag for the two special event keys in the pinned recurrence rule |
| `long_indel_pass`, `bcbio_pass`, `di_tri_vard_pass`, `long100_indel_pass` | Four supplied pass flags |
| `FP_Filter_` followed by each of `DETP20 MMQS100 MMQSD50 NRC PB10 RLD25 MVC4 SB1` | Eight separate failure flags |
| `status`, `gt_AF`, `gt_AD_alt`, `AltFwd`, `AltRev`, `pon_pvalue` each suffixed with each of `_Mutect`, `_Lofreq`, `_Vardict` | Eighteen separate caller fields |

For example, `status_Mutect` takes `PASS`, `FILTERED` or `NA`. Normalize
a reported nonpassing result to `FILTERED`. Set all six fields of an absent
caller to `NA`. For a reported caller only its panel P value may be `NA`.
At least one caller must report. Use the original supplied alternate
depth and the two directional counts independently.

The [ArCH guide](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/README.md)
points to the following two scripts. The Java implementation uses their
defaults for complete normalized inputs. The study's run-specific
configuration and full prefilter results were unavailable.

1. [Combine](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/R_Docker/combine/ArCHCombine.R#L74-L145)
   averages VAF and alternate depth over all reporting callers, including
   filtered results. Require at least one panel P value and every observed
   value at most `--pon-p` (default 2.114164905e-6), mean VAF at least
   0.001, absolute difference from the panel mean divided by panel SD at
   least 1.96 and all four supplied pass flags. A nonzero difference over
   zero SD passes as infinite. Zero over zero fails as undefined.
2. [Postprocessing](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/R_Docker/post_pipeline/ArCHPostPipeline.R#L61-L142)
   caps observed P values again at 2.1e-6. Require the first six failure
   flags clear. MVC4 applies only above mean depth 5 and SB1 only above
   10. Require `ch_pd >= 1`, at least one PASS, VAF at least 0.01 when
   only Mutect reports, and no synonymous-only flag. One caller must
   show both directional proportions in [0.1, 0.9]. Independently,
   one must have depth at least 5 and positive counts in both directions.
3. Across surviving rows per event compute median VAF over observations
   and count distinct subjects. Exclude events observed in multiple people
   at median VAF ≥0.35 with both support counts zero. Compute N as distinct
   people still represented. Retain the earlier per-event statistics.
   Exclude events seen in at least max(ceil(0.06 N), 5) people unless
   the exception flag is set and row VAF ≥0.05. Separately exclude events
   seen in more than max(ceil(0.03 N), 2) people with `n.HGVSc <= 25`
   and `CosmicCount <= 50`. An unresolved support comparison that determines
   eligibility excludes the row with an explicit unknown reason.

`review.tsv` preserves each input row's identifiers, calculated evidence,
retention state and exclusion reasons. The first reason follows the Java
audit order. Group statistics are unavailable for rows excluded before
grouping. Upstream data processing, calling, annotation, panel testing,
special-key recognition, further driver and germline rules, manual review
and downstream modeling are outside this command. Do not feed retained
rows directly into the two study summaries in place of curated data.

## Published measurements

- **bins** takes a unique `id`, `group_id` (opaque gene group or `NA`),
  `stage` (`pre` for exactly the authors' pre-treatment category and
  `other` otherwise), and `average_AF` (or `NA`). The
  [Figure 2b code](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd#L370-L390)
  counts eligible pre-treatment observations within each group starting at
  0.002, 0.005, 0.01 and 0.05 inclusive. Missing measurements and missing
  groups are excluded. `bins.tsv` includes empty cells for represented groups.
- **growth** takes a unique pair `id`, `preVAF`, `postVAF` (either may
  be `NA`) and positive `change_in_days` including fractional days.
  `growth.tsv` reports the natural log of post/pre VAF divided by elapsed
  days. Missing and zero values have no finite rate here. No substitutions
  are made. Sensitivity uses ≥0.002 at both times as observed in the public
  data. The paper's wording suggests strict >0.002, so
  `above_0_002_both` flags that subset separately.

## Reproduce the checks

```sh
python -I -B -X utf8 docs/literature/blood-ensemble/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out NEW.json
```

Use an existing writable scratch directory. The standard-library verifier
checks seven SHA-256 pins in memory and passes only temporary numeric tables
with surrogate identifiers to Java. It checks 25 synthetic ensemble rows
against hand-calculated rules, with 19 passing initial review, 17 remaining
after the median filter and 8 after recurrence. It checks both error paths.
It does not run ArCH or validate upstream calling accuracy.

The [public study tables](https://github.com/kbolton-lab/PARPCarbo_CH/tree/a2023efc2d0cf73ba67271f7b58673febd577997/data)
provide two independent checks.

- Of 2,758 records, 965 qualify for Figure 2b. All 36 group-by-bin counts
  and percentages match the decimal-bin reconstruction. Totals are 495,
  197, 198 and 75. The first bin is 51.30% of eligible records versus the
  paper's approximate 50%.
- Of 1,391 pairs, 1,310 have finite rates. The other 81 include a zero and
  the source reports 65 `Inf`, 14 `#NAME?` and two blanks. The sensitivity
  column has 799 finite rates versus 773 using strict thresholds. Finite
  rates match the direct log ratio to 1e-15 per day. Compared with the
  published numeric columns, 17 primary and 12 sensitivity values differ
  by more than 1e-8 per day. The maximum absolute discrepancy is
  4.657e-8 per day. The released values do not establish its cause.
