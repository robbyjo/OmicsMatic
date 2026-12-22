# Flagger coverage model and human cohort review

[P235](https://doi.org/10.1016/j.ajhg.2024.06.007) reports using Flagger and Nucfreq to assess regional reliability. The paper cites [Liao et al.](https://doi.org/10.1038/s41586-023-05896-x) without specifying a Flagger release. The [historical HPRC documentation](https://github.com/mobinasri/flagger/blob/35e2827980f7da9b348a527ca376336ffad8472e/README.md#running-flagger-on-hprc-assemblies) identifies v0.1 results. The Java command therefore uses the [v0.1 numerical fit](https://github.com/mobinasri/flagger/blob/ab82fa88d58a7916ec1bea7193c2728c6bcc371b/programs/src/fit_gmm.py) as its comparison. The precise release and fitted parameters for P235 remain unknown.

**Check status and warnings before interpreting results.** SKIP3 means a required input is unavailable. Restore the named file. FAIL2 means a record or fit failed validation. Check the histogram order, frequencies, start value and identifiers. Read `WARNINGS.md` and `analysis-status.json`, then retry in a fresh output folder. Even with exit 0, inspect convergence and any unmatched exclusions. Treat missing values as unresolved.

[Review existing assembly-space calls with flagger regions](flagger/REGIONS.md). Measure coverage, flags and conflicts in named intervals or reproduce HPRC Supplementary Table 5. The histogram fit and cohort accounting below are independent checks. These commands require prepared numeric tables. They cannot recover original sequence observations or the full P235 visual review.

## Fit one prepared histogram

```sh
java -jar omicsmatic.jar flagger fit --input histogram.tsv --out estimated
java -jar omicsmatic.jar flagger fit --input histogram.tsv --start 16 --out specified
```

Use the installed JAR name. Input is UTF-8 text, optionally gzip-compressed. Each row contains an integer bin and a nonnegative integer frequency, separated by whitespace. The header `coverage frequency` is optional. Start at 0, give every bin once in ascending order and include zero frequencies. This preserves the order and indexing expected by the historical model. The final supplied bin affects the number of components. Use the following small histogram to check convergence warnings. With an inferred start of 7, this example hits the 500-iteration limit. With `--start 16` it converges in 86 iterations to a mean of about 12.30. These two outcomes illustrate sensitivity to initialization. Neither establishes a reliable estimate for the study.

```text
coverage frequency
0 1
1 3
2 5
3 9
4 23
5 48
6 65
7 52
8 26
9 11
10 5
11 2
12 1
```

`--start` supplies a positive starting single-copy mean. Without it, v0.1 selects the last positive bin exceeding 75% of the maximum positive-bin frequency after the first increase. If this fails, check the input and supply a justified starting value. Total frequency must be below 2⁵³. The in-memory calculation accepts at most two million bin-component pairs.

### Model and output

The [historical estimator](https://github.com/mobinasri/flagger/blob/ab82fa88d58a7916ec1bea7193c2728c6bcc371b/programs/src/coverage_frequency_distribution_extra_constrained_poisson.py) uses a Poisson error component and normal components with both mean and variance proportional to their multiplicities. The duplicated component uses a factor of one half. The single-copy component uses a factor of one. Higher integer multiples are combined under the collapsed label. Expectation maximization stops at the source convergence tolerance of 0.0001 or after 500 iterations.

Several source details affect reproducibility. The Poisson update uses only bins 0 through 9. The duplicated component contributes twice to the mean update and once to the variance update. The convergence test omits weights above multiplicity two. The implementation preserves these choices and the source pseudocount denominator.

| File | Interpretation |
| --- | --- |
| `summary.tsv` | Starting mean, iteration count, convergence, fitted mean and variance, error rate, weight sum, scale bin and bins with zero density |
| `components.tsv` | Component indices and fitted weights. The weight sum can differ from one because the error update stops at bin 9. |
| `probabilities.tsv` | Observed frequencies, fitted values and four posterior columns for each bin. Fitted values scale the mixture density to the observed frequency at the first most frequent bin. |

The output keeps full numeric precision. The original driver prints four decimals. The collapsed probability uses the residual after subtracting the other three probabilities in source order. Retain machine-precision deviations near zero. **A bin with zero density receives a residual of one by construction.** Check `zero_density_bins` and exclude these bins from interpretation. An all-zero input returns a zero table and a warning without estimating parameters. A degenerate mean or variance stops the run.

## Reconcile the reported exclusions

```sh
java -jar omicsmatic.jar flagger cohort --input people.tsv --excluded excluded.tsv --out checked
```

Use a tab-delimited roster with columns `subject` and `cohort`. Each person contributes two observations. Supply `subject` and `excluded` in a second table, one row per excluded person with count 1 or 2. A header alone indicates no exclusions. Use anonymous keys with letters, digits, underscores, dots and hyphens beginning with a letter, digit or underscore. Reserve NA for missing data. Matches are case-sensitive. Duplicated keys fail validation.

The command records exact matching in `exclusions.tsv` and group totals in `cohorts.tsv`. In `summary.tsv`, `reported_remaining` is the result of subtracting all reported exclusions, even if some keys do not match. `verified_remaining` requires every key to match. This operation checks the published accounting independently of the mixture fit.

**P235 has an unresolved identifier.** [Tables S1 and S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx) list 29 HPRC, 18 HPRC_PLUS and 57 HGSVC participants. The [Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) report two exclusions, one each for HG01114 and HG02509. HG01114 occurs in S2. HG02509 is absent from both roster sheets. The reported 206 of 208 follows arithmetically. The verified remaining count stays NA pending confirmation of the unmatched identifier. No substitute was inferred.

## Independent validation

```sh
python verify.py --source private-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

[verify.py](flagger/verify.py) uses Python 3 with SciPy and openpyxl. It accepts cached copies of the two public Python files, `PMC11344006.1.xml` and `mmc2.xlsx` under their original names. Otherwise it fetches temporary copies and checks their pinned SHA-256 digests before using them. If retrieval, runtime installation or execution is unavailable, skip the independent comparison and retain the warning. The Java commands require none of these dependencies.

Four synthetic cases with inferred and specified starting values converged in 29, 12, 29 and 8 iterations. Across 335 bins, 39 fitted parameters agreed with the source within 4 × 10⁻¹⁵. All 1,340 posterior comparisons agreed within 10⁻¹⁵. A separate SciPy density calculation agreed within 3 × 10⁻¹⁶. The maximum scaled frequency difference was 4.1 × 10⁻¹². The verifier also checks all 1,675 four-decimal values from the original numerical launcher. The study comparison checks cohort accounting only. Its original regional histograms and visual assessments were unavailable.
