# RePlow replicate statistics for P165

[P165](https://doi.org/10.1038/s41588-026-02673-0) required a positive log ratio in both replicates after the joint comparison. These commands evaluate the published statistical model from [Kim et al., equations 2 through 10](https://doi.org/10.1038/s41467-019-09026-y) on prepared numeric summaries. They also review existing log ratios and compare the two published columns of Supplementary Table 5. The Java implementation uses the published equations independently. It has no dependency on the original RePlow program.

**Check these warnings before using a decision.**

- **SKIP3** means a named input is missing. Restore the file before retrying. **FAIL2** means a calculation or input check failed. Inspect `WARNINGS.md` and `analysis-status.json`, correct the indicated problem and use a new output directory. Check warnings even after success.
- **The individual log ratio is ambiguous.** The paper specifies a strict sign test, but does not provide the original individual scores in Table 5. Prefer `retain` when original scores are available. The two `score` choices below are separate interpretations. Neither has been verified as the study’s historical code.
- **Keep unavailable values separate.** Zero variance makes the normal density undefined. An affected score and decision are recorded as `NA`. The implementation never adds a pseudocount. No clinical interpretation is supported.

## Review existing scores

```sh
java -jar omicsmatic.jar replow retain --input reported.tsv --out review
```

Use the installed JAR and a fresh directory. All inputs are UTF-8 tab-delimited files with headers, optionally gzip-compressed. Use unique anonymous identifiers for each comparison. For `id` and `group`, use letters, digits, underscores, dots or hyphens beginning with a letter, digit or underscore. Reserve NA for missing data.

The columns are `id`, `joint`, `individual_1` and `individual_2`. Supply finite log ratios with the same direction, positive in favor of the alternative. The base does not affect the result when it exceeds one. The command retains a row only when all three quantities are strictly positive. A joint value of 4 with individual values of 8 and −1 fails the replicate test. See `decisions.tsv` and `summary.tsv`.

## Calculate log ratios from paired measurements

```sh
java -jar omicsmatic.jar replow score --input paired.tsv --background controls.tsv --individual component --out component
java -jar omicsmatic.jar replow score --input paired.tsv --background controls.tsv --individual standalone --out standalone
```

Use one background population per run. Supply one row per observation in `paired.tsv`.

| Column | Meaning |
| --- | --- |
| `id`, `group` | Unique comparison ID and the corresponding background class |
| `total_1`, `total_2` | Positive integer denominators |
| `observed_1`, `observed_2` | Observed integer counts between zero and the denominator |
| `expected_1`, `expected_2` | Previously calculated expected error counts from equation 3, possibly fractional, between zero and the observed count |

For `controls.tsv`, provide one row for each group and replicate. P165 reports six background classes. Keep distinct classes separate. The command accepts supplied sufficient statistics after background selection. It cannot verify selection or class assignment.

| Column | Meaning |
| --- | --- |
| `group`, `replicate` | Background class and replicate number 1 or 2 |
| `eligible`, `positive` | Overall denominator and number of observations with positive adjusted counts in this replicate. Repeat these two totals unchanged across its groups. |
| `group_positive` | Number of positive observations used for the group fit |
| `sum_fraction` | Sum of their adjusted fractions, in fractional units |

All control counts and sums must be positive. The exponential rate is the group count divided by the sum of fractions. The implementation fits each group separately within each replicate. The overall background frequency is the arithmetic mean of the two replicate proportions. A control table with no positive observations cannot define this model.

The adjusted count is observed minus expected. Dividing by the total gives the adjusted fraction. The shared mean is the unweighted average of the two fractions. The alternative is a normal density on the fraction scale, with variance equal to the shared mean times its complement divided by the replicate total. The background is an exponential density evaluated on the same scale. The log ratio uses natural logs. The joint score sums the two log density differences and adds the log of the prior frequency divided by the background frequency **once**. The optional `--prior` is the alternative frequency in equation 4. Its default is 0.000003 from the method paper.

The `component` option tests each replicate’s log density difference at the shared mean, without repeating the prior. The `standalone` option estimates each mean from that replicate alone and uses its own background proportion and the supplied prior. Both write the same joint calculation. Inspect the fitted rates in `background.tsv`, all components and the selected interpretation in `scores.tsv`, and aggregate counts in `summary.tsv`.

## Check the released fraction columns

```sh
java -jar omicsmatic.jar replow fractions --input table5.tsv --out agreement
```

Export the two columns `BAF` and `BAF_ampseq` from [Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447109.1/41588_2026_2673_MOESM4_ESM.xlsx). Each value must be a fraction between 0 and 1. This separate descriptive check compares the columns in that order. It reports paired differences, mean absolute difference, Pearson correlation and the strict 10% threshold highlighted in Figure 4. The two columns are separate measurements. They are **not** the two inputs to the replicate model.

The released 844 pairs had Pearson correlation 0.9710911. BAF was higher in 485 rows, lower in 328 and equal in 31. Both columns identified the same ten rows above 10%. Table 5 cannot establish the results for excluded observations.

## Reproduce the checks

Run [verify.py](replow/verify.py) with Python 3.11 or later and openpyxl. Provide the pinned workbook as `p165.xlsx` in the source folder or permit temporary retrieval from PMC. If installation or retrieval is unavailable, skip this independent check. The Java commands require neither Python nor network access.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The verifier evaluates density ratios directly in 50-digit decimal arithmetic for 360 synthetic pairs across six background groups. Both interpretations reproduced the separate reference to within 6 × 10⁻¹⁴ across 5,040 values. The two interpretations retained 149 and 67 synthetic pairs respectively. The verifier also checks all 27 sign combinations and every published fraction pair. These checks do not reproduce the original upstream preprocessing, background selection or licensed executable.
