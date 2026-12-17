# VarScan statistical review of human leukemia panels

[R006](https://doi.org/10.1038/s41588-024-01929-x) used VarScan for insertions and deletions in an 80-gene panel. The [supplementary methods, PDF pages 10–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) identify MuTect separately for single nucleotide variants. The publication does not specify the VarScan version or command settings. This native Java comparison uses [VarScan 2.4.6](https://github.com/dkoboldt/varscan/releases/tag/v2.4.6), available before the study was published.

**Check status before using results.** SKIP3 means an input is missing. Restore it and rerun. FAIL2 means invalid input or another processing failure. Check the error, `WARNINGS.md` and `analysis-status.json`, correct the source and rerun in a new directory. Review warnings on successful runs, including unresolved flags, numerical limits and incompatible percentages. Both commands work offline without a VarScan installation.

## Panel evidence

```sh
java -jar omicsmatic.jar varscan panel --input counts.tsv.gz --out review
```

Use the installed JAR and a UTF-8 TSV file, optionally gzip-compressed. Include exactly the following columns in any order. Supply one previously summarized human panel finding per row. Do not supply identifiers linked to people or genomic sequence files.

| Columns | Values |
| --- | --- |
| `id` | Unique opaque label of up to 80 letters, digits, underscores, dots or hyphens, beginning with a letter, digit or underscore. Reserve NA for unknown flags. |
| `ref_plus`, `ref_minus` | Reference counts by direction. |
| `alt_plus`, `alt_minus` | Counts for the indel being reviewed by direction. |
| `other_plus`, `other_minus` | Remaining counts contributing to the same total, excluding those already counted. Enter zero for a two-category summary. |
| `amplicons`, `below15` | Total represented for the sample and gene, then the number with depth strictly below 15. |
| `nonsynonymous`, `in_1000g`, `common_dbsnp142` | Supplied coding and population review flags. |
| `low_quality_region`, `universal_with_controls`, `noisy_sample` | Supplied review flags for regional quality concerns, presence in all samples including controls, and exclusion of a noisy sample. Apply the same sample-level flag to all its findings. |

Counts are nonnegative integers. At least one reference or index observation is required. Total depth is limited to two million observations per row to bound memory and tail summation time. Supply a positive amplicon total and a subset count no larger than the total. Flags use 1 for yes, 0 for no and NA for unknown.

### Two separate checks

The first is a comparison with the released numerical functions. The reported fraction in `panel.tsv` divides the index count by all six counts combined. The source calculates an adjusted indel depth but uses the original total for the fraction. Match the supplied categories to that original total. The significance test uses only reference and index counts. It always evaluates the numerical function here, with no command-level shortcut for a disabled test. With their sum N, the expected second cell in the baseline row is floor(0.001 × N). The first cell is the remainder. The second row is the observed reference and index counts.

The Fisher calculation includes the observed table, sums the right tail, and uses the left tail when the right tail reaches 0.999. This reproduces the source rule even when it differs from taking the smaller tail. A value that rounds above one or underflows to zero is preserved with a warning.

The directional comparison follows the 2.4.6 `strandFilter` method. An index positive-direction fraction in the inclusive interval [0.1, 0.9] or an absent index yields an untested value of one. Otherwise the reference direction counts form the first row and index direction counts form the second. With fewer than two reference observations the first row splits the index total equally, placing the remainder in its second cell. The comparison flags a failure if the reference fraction is in [0.1, 0.9] or the fallback is used, and the selected probability is strictly below 0.01. This threshold is the source default used as a comparison. The study did not report this setting.

The second check is the study's separate review of previously identified findings. Depth below 15, frequency below 0.02 and support in only one direction when both were observed are exclusions. The supplied coding flag must be positive and all other flags negative. The study's gene-coverage rule marks an assessment unevaluable when at least 85% of amplicons fall below depth 15. The gene flag has priority over row exclusions, which take priority over missing flags. The output retains all recorded reasons and unknown fields. The two Fisher probabilities and the separate strand filter do not determine this review result.

**Retained for review is provisional.** Visual inspection, integrated calling, reannotation, the separate population-frequency curation step and gene-specific exceptions remain outside the operation. The command neither generates original calls nor infers clinical status.

## Published cohort rates

```sh
java -jar omicsmatic.jar varscan cohort --input rates.tsv --out table1
```

Use exactly `id`, `alliance` and `beataml`. Enter Table 1 rates as fractions from 0 to 1 with up to four decimal places. Each column of `cohort.tsv` reports a count compatible with the stated denominator after rounding to two percentage decimals. It returns NA if none exists. These are arithmetic checks on combined, curated cohort rates. They cannot establish the original caller or recover patient records.

The [public Table 1 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) contains 162 rows. All Alliance rates were compatible with 100 and 161 BeatAML rates were compatible with 323. FLT3 was reported at 25.00% in BeatAML. Neither 80/323 nor 81/323 rounds to that percentage. Check effective denominators or display rounding before interpretation. The workbook does not resolve the cause.

## Independent validation

[verify.py](varscan/verify.py) requires Python 3 with SciPy and a JDK with `javac` beside `java`. Provide a private folder containing the workbook above and the unmodified [2.4.6 JAR](https://github.com/dkoboldt/varscan/blob/99ba0e047d7f048d533f411edb6bb1a189a4fa5d/VarScan.v2.4.6.jar). The verifier checks SHA-256 for both files. Review the [upstream terms](https://github.com/dkoboldt/varscan/releases/tag/v2.4.6) first. Eligible academic, government and nonprofit institutions may use it noncommercially. Skip the reference comparison if use is unauthorized or installation is disallowed. No upstream JAR is distributed.

```sh
python verify.py --source private-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-result.json
```

All 245 synthetic examples matched the reference probabilities and strand decisions, including 87 switches to the left tail. Independent SciPy hypergeometric probabilities differed by at most 4.49 × 10⁻¹¹. Enumeration checked all 324 displayed cohort percentages. These checks do not verify the unavailable original individual count summaries.
