# Test proportions and calculate statistical power

Both commands run locally in Java. Use a new output directory for each run. They accept tab-separated input with a header and optional gzip compression. The [three catalog observations](catalog-20261225-r11/tool-uses.tsv#L4399-L4401) record what the authors reported.

**Read WARNINGS.md before using the results.** Exit 3 skips an unavailable input. Restore the indicated file and rerun. Exit 2 means the analysis failed. Correct the reported field or design and retry. A bad row prevents the whole batch from publishing partial tables.

## Compare aggregate counts

[Billing et al.](https://doi.org/10.1038/s41586-026-11048-8) used a two-sided Pearson test in R 4.3.2. Save these counts as `counts.tsv`. The denominator counts junctions. The [published figure transcription](ampliconarchitect/PAPERS.md) gives the three classes pooled in the second row.

```tsv
group	successes	trials
ecDNA	134	28682
other	163	51596
```

```sh
java -jar omicsmatic.jar r-stats prop-test --input counts.tsv --out junctions
```

The ecDNA and pooled rates are 0.4672% and 0.3159%. The estimated difference is 0.1513 percentage points, with a 95% interval of 0.0560 to 0.2466 percentage points. The corrected test gives χ²(1) = 11.03835 and *P* = 0.000892464, consistent with the published 0.000892. The default continuity correction is inferred from this match. With `--correct false`, *P* = 0.000716836. This check starts at the reported counts.

- Use whole counts with `0 ≤ successes ≤ trials` and positive trials up to 2,147,483,647. Give each group a unique name per test. To batch independent comparisons, add a `test` column. Keep one row per group per test. Supply complete cases.
- For one group the default null is 0.5. Change it using `--null 0.4` for all single-group tests or add a `p` column for row-specific probabilities. Use only one of these mechanisms. For multiple groups the default tests equality. A complete vector of probabilities instead tests each group against its specified value. Leave all `p` cells blank or NA within an equality test.
- `results.tsv` contains the statistic, degrees of freedom, P value and effective correction. The default `--conf-level 0.95` interval covers a single proportion or the first minus second proportion under two-group equality. These two designs support `--alternative less` and `greater`. Other omnibus designs use `two.sided`. See `estimates.tsv` for observed and null proportions.
- `--pairwise true --adjust holm` adds `pairwise.tsv` for equality tests. The later group comes first in each pair, following R's lower triangle. This determines the direction of one-sided comparisons. Other adjustments are hochberg, hommel, bonferroni, BH, fdr, BY and none. Adjustments apply within each test to finite pairwise P values. No adjustment is applied across test IDs.
- **Check the approximation.** Expected counts below five trigger a warning. Consider an exact test when the approximation is unreliable. All-zero or all-success pooled counts yield an undefined statistic and P value, recorded as NA. An exact binomial test and a score test can give different results.

[Pich et al.](https://doi.org/10.1038/s41586-025-09792-4) name `prop.test` for comparisons against 0.5 and against a cross-sample median. Use one test per comparison and supply the intended baseline in `p`. The public validation uses synthetic counts. **Study replay remains skipped** pending the eligible SNP counts, denominators, filters and definition of the median.

## Plan or evaluate a design

Save this synthetic example as `designs.tsv`. The first row solves for observations per group. The second checks power at a chosen group size. The last calculates a signed effect.

```tsv
test	d	n	power	p1	p2	id
t	0.5		0.8			plan
t	0.5	64				check
ES.h				0.3	0.2	effect
```

```sh
java -jar omicsmatic.jar pwr --input designs.tsv --out planning
```

Use unique IDs. A mixed table may contain the union of the required columns. Leave unrelated fields blank. For a power test, leave exactly one required numeric parameter missing among the row's parameters, `power` and `sig.level`. A blank or omitted `sig.level` defaults to 0.05. Enter literal `NA` to solve it. Supplied power and significance level must lie strictly between zero and one.

| test | Parameters | Meaning |
|---|---|---|
| p, 2p | h, n | One proportion or two equal-size groups, arcsine effect |
| 2p2n | h, n1, n2 | Two unequal-size groups |
| norm | d, n | One normal mean with known standard deviation |
| t | d, n | Two equal-size groups by default. Set type to one.sample, two.sample or paired |
| t2n | d, n1, n2 | Two independent groups with a common variance |
| r | r, n | Correlation with absolute value below one, n ≥ 4 |
| anova | k, n, f | k groups of n observations each |
| f2 | u, v, f2 | Numerator and denominator degrees of freedom and Cohen's f² |
| chisq | N, w, df | Total observations, effect and fixed degrees of freedom |

For the first seven tests, `alternative` defaults to `two.sided`. Use signed effects for `less` or `greater`. Two-sided tests use effect magnitudes. The correlation calculation preserves the requested signed input for a one-sided test. For paired t tests, n counts pairs. For balanced two-group comparisons n is per group. Require at least two observations per arm for unequal sizes, t and ANOVA. The inverse search uses the package's brackets and absolute tolerance of 0.0001220703125. A design may have no root inside its search interval.

Read `solved` and `value` in `power.tsv` for the unrounded answer. Inverse calculations retain the target and show `recomputed_power`. Solving for n, n1, n2, k or N adds `ceiling` and `ceiling_power`. Check any shortfall before adopting a rounded count. For the example, n is approximately 63.77 per arm, rounded to 64, giving about 0.801 power.

Effect-only rows use `ES.h` with p1 and p2, `ES.w1` with probability vectors P0 and P1, or `ES.w2` with a joint probability matrix P. Separate cells with commas and matrix rows with semicolons. Vectors and the entire joint matrix must each sum to one within 1e-10. Expected cells must be positive. `cohen.ES` accepts `test.family` p, t, r, anov, chisq or f2 and `size` small, medium or large. These conventional sizes can also be entered in effect fields. Review whether the assumptions and design fit the study.

[P075](https://doi.org/10.1038/s41588-026-02776-8) reports using pwr prospectively with prior or pilot data. **The original design is unknown.** Obtain the test family, pilot effect, significance level, target power and allocation before claiming an original sample-size calculation. Observed group sizes cannot establish these inputs.

## Repeat the checks

See the [comparison record](proportion-power/RESULTS.json), [R prop.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/prop.test.html) and [CRAN pwr](https://cran.r-project.org/package=pwr). The optional validation needs Python 3, an R installation with pwr 1.3-0 and a built JAR. It runs the [reference designs](../../tools/literature/proportion-power/reference.R), [count comparisons](../../tools/literature/proportion-power/study.py) and failure controls. It checks scalar calculations and TSV outputs. Plotting, R object classes, implicit recycling, malformed probabilities and unrestricted extreme-tail behavior are outside this validation.

```sh
python -B tools/literature/proportion-power/compare.py --jar omicsmatic.jar --out new-checks
```
