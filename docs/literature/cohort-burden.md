# Human cohort burden from reported scores

[The popEVE study, P103](https://doi.org/10.1038/s41588-025-02400-1) combines a threshold on a precomputed statistic with a gene-level test. This Java command implements the numerical test in equation 21 and reviews aggregate evidence using the Supplementary Table 6 conventions. Use one human cohort per run with pseudonymous group identifiers. The inputs contain no individual records. The command does not train a model, evaluate sequences, estimate mutation rates or make clinical classifications.

## Check the status first

**SKIP3** means a file was unavailable. Restore the indicated file, or skip the analysis if you lack access. **FAIL2** means the analysis failed. Check the headers, units, group keys and any error in `WARNINGS.md`. Retry in a new directory. Both codes leave only diagnostics. For an exit of zero, inspect `analysis-status.json` and review warnings before using results.

## Collapse aggregate scores

Supply tab-separated UTF-8 files. Each group has one observed nonpositive total on the same scale as its null scores, and an expected count for the cohort. These are distinct statistics. In particular, a minimum score, sum of raw model predictions or mean expectation cannot replace an observed burden unless its construction is independently justified.

```text
gene	s_obs	n_exp
g1	-1	1
g2	-2	0.4
```

The null table gives the possible nonpositive contributions of a single event and positive relative weights. Aggregate identical values within each group first. Supply the appropriate pooled reference separately under the reserved key `BACKGROUND`. Its weights describe the full reference population. They cannot in general be recovered by pooling only the groups in a test file. This example is synthetic.

```text
gene	score	weight
g1	-1	1
g1	0	1
g2	-1	1
BACKGROUND	-1	1
BACKGROUND	0	3
```

Substitute the installed JAR name in these examples.

```sh
java -jar omicsmatic.jar cohort-burden collapse --input cohort.tsv --null histograms.tsv --method exact --out exact-run
java -jar omicsmatic.jar cohort-burden collapse --input cohort.tsv --null histograms.tsv --method simulate --draws 10000 --seed 1 --out simulation
```

For each event count, calculate the probability of a sum at or below the observed total under each of the two weighted distributions. Multiply these two conditional tails, then average the product over the Poisson count with mean `n_exp`. Both tails use **the same count**. In P103 the prose also describes an upper tail. This command follows equation 21 for signed nonpositive scores, including ties. A zero target always returns one. At zero expected count, a negative target returns zero.

- `exact` convolves discrete masses for each count. An accumulated burden at or past the target cannot reverse because contributions are nonpositive. Merge those states. This gives exact conditional sums up to floating-point arithmetic. Scores use a shared decimal grid with signed 64-bit magnitudes to preserve decimal ties.
- `simulate` draws independent weighted paths for the group and the pooled distribution. Each path advances one count at a time. The per-group random streams depend on the key and seed. Row order does not change the result. The default is 10,000 paths per distribution. This follows the study's reported simulation count with an independent randomization scheme.
- Both calculations scale Poisson weights at the mode. Stop once the remaining geometric upper bound relative to retained mass is at most 10⁻¹⁴, then renormalize. `collapse.tsv` reports the last count, tail bound and method. **The bound excludes simulation error.** Check sampling variability with independent seeds. Confirm very small probabilities by exact evaluation where feasible. A printed zero can reflect insufficient resolution.
- Exact convolution stops above one million distinct states or 25 million transitions per step. Use simulation for dense supports. Use at most ten million draws per seed. The per-group expected count must be in [0, 1000000]. Confirm the decimal scale if a grid value overflows.

## Review evidence and exclusions

Use the minimum reported score and the collapse probability for each unique group. The example shows inline probabilities. To use the two-step procedure, omit the `collapse_pvalue` column and supply `--p-values exact-run/collapse.tsv`. The join requires the same keys in both inputs and rejects duplicates.

```text
gene	min_score	collapse_pvalue	ukbb_flag	pathogenic_flag	constraint_flag	known
g1	-5.056	0.31	0	0	0	1
g2	NA	0.000001	0	0	1	0
```

```sh
java -jar omicsmatic.jar cohort-burden review --input review.tsv --missing unknown --out reviewed
```

Supply literal `NA` for unavailable values. Flags also accept true/false, yes/no and 1/0. The threshold test is inclusive at −5.056. The burden test is strict at 0.05 / 18,395 as specified in Methods. The article also prints a shorter cutoff of 2.71 × 10⁻⁶. Keep the Methods denominator even though the public table contains 18,394 data rows. Both cutoffs give the same decisions on this release.

The union passes when either test is positive. An affirmative value in any of the three exclusion columns prevents inclusion. This rule reproduces the table empirically. The `known` flag only affects the additional `included_without_known` column. It cannot establish novelty. The output files are `decisions.tsv` and `summary.tsv`.

- Use `--missing unknown` to retain uncertainty. A missing score or probability leaves the corresponding test unknown. A definite positive test still establishes the union. An unknown exclusion leaves a possible inclusion unresolved.
- Use `--missing published` only to reproduce the released table's convention. Unavailable numerical tests count as no hit. Unknown flags still propagate when consequential.

## Independent verification

The [verifier](cohort-burden/verify.py) requires Python 3 and openpyxl. It checks the SHA-256 of the [public workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM3_ESM.xlsx) in the source directory or streams that workbook into memory. Only aggregate columns in Tables 6–8 are used. Table 5 is not processed.

```sh
python verify.py --source public-inputs --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

| Evidence | Result and interpretation |
| --- | --- |
| Table 6 | All 18,394 rows match for the threshold, collapse and final flags. There are 384 threshold hits, 265 collapse hits, 467 in the union and 442 after exclusions. The abstract gives 442 and the Results section gives 410. |
| Novelty | Removing rows marked known leaves 124. The paper reports 123 novel candidates. The 119 threshold hits in that subset agree with the direct Table 7 set. Table 8's denovo_novel column contains no true values. Preserve those distinctions. |
| Controls | Under the explicit assumption of a constant contribution per event, all 2,670 computed probabilities agree with independent Poisson tails within 2 × 10⁻¹⁴. Only 2,627 match the reported probabilities within 10⁻¹⁰. The largest difference is about 0.2305. None of the released control probabilities passes the study cutoff. |
| Weighted calculation | An independent binomial expansion checks 32 simulated examples. The maximum absolute differences were below 6 × 10⁻¹⁵ for exact calculations and 0.0032 for 10,000 paths with seed 1203. These are observed differences on the controls. |

The workbook provides summary statistics and reported probabilities. It lacks the complete weighted null distributions required to refit the gene tests. The flag comparison uses the published probabilities. Keep that comparison separate from the count-only sensitivity analysis and the independent weighted examples.
