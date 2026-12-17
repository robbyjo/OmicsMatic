# Comparing two independent cohorts

[R006, Statistics and reproducibility](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) reports Wilcoxon rank-sum tests for continuous variables and describes two-sided comparisons in figure legends. The authors list R, SAS and TIBCO Spotfire S+ jointly. They do not specify the package, exact-test rule or corrections for each rank-sum test. This Java implementation covers independent quantitative comparisons. It does not reproduce the study's patient analyses, categorical tests or survival models.

## Prepare a comparison

Supply one tab-separated row per independent person. Use a unique, nonidentifying `id`, a `group` matching one of the two specified labels and one or more distinct numerical variables. Include units in the column names when helpful. The example is synthetic.

```text
id	group	age_years	score
p01	A	39	4
p02	A	45	NA
p03	A	51	3
p04	B	48	4
p05	B	60	6
p06	B	60	5
```

```sh
java -jar omicsmatic.jar cohort-ranks compare --input cohort.tsv --first A --second B --out comparison
```

Use a new output directory. Inputs may be gzipped with a `.gz` suffix. Supply decimal values using a period and optional scientific notation. Numeric entries may contain up to 128 characters with decimal scale from −1,000 to 1,000. Empty cells, `NA` and `.` are omitted separately in each variable by default. `--missing error` rejects any such cell. `NaN` and infinity are invalid. Missingness can change the population being compared. Always check denominators. Subject IDs are used only to reject blank or duplicate entries.

**Use independent groups.** Repeated measures, matched pairs and clustered observations need methods that account for dependence. The rank-sum test compares distributions. Interpreting a difference as a median shift requires additional assumptions about distribution shape. This analysis neither adjusts for confounding nor establishes causation.

## Read the tables

- `summaries.tsv` gives observed and missing counts, minimum, linearly interpolated quartiles, median and maximum by group. The range is the observed minimum to maximum. Quartile interpolation uses the zero-based position `(n−1)q`.
- `tests.tsv` reports one row per variable. `rank_sum_first` is the first group's sum of pooled midranks. Subtracting `n_first(n_first+1)/2` gives `u_first`. That statistic counts first-group wins plus half the tied cross-group pairs. `u_second` counts the opposite direction. `superiority` divides `u_first` by all cross-group pairs. It estimates how often a randomly chosen first-group value exceeds a second-group value, crediting half of ties.
- `tie_blocks` counts distinct pooled values occurring at least twice. `tied_observations` counts all observations in those blocks. `p` is unadjusted. Plan multiplicity control for families of comparisons. `neg_log10_p` retains the negative base-10 logarithm for tiny probabilities.
- `--alternative two-sided` is the default. `greater` tests for larger first-group values and `less` for smaller first-group values. Specify the direction before reviewing results.

## Choose the calculation

`--method auto` uses the combined number observed for each variable. Up to 60, the program counts every label assignment conditional on the observed values and group sizes. Dynamic programming on doubled midranks preserves half ranks and counts tied observations separately. The two-sided probability doubles the smaller inclusive one-sided tail, capped at one. `assignments` gives the total number of assignments. `--method exact` fails if a testable variable exceeds this limit.

For larger samples or `--method asymptotic`, `z` uses a normal approximation centered at half the product of group sizes. With total N and pooled tie-block sizes t, the default variance is the product of group sizes divided by 12 times `N + 1 − Σ(t³ − t)/(N(N−1))`. The continuity correction moves the two-sided deviation toward zero by up to 0.5 U units and includes the boundary in one-sided tails. `--continuity false` and `--tie-correction false` disable the respective corrections only for the approximation. Retain the variance correction for tied data. The approximation can be unreliable when one group is small.

**Check `status`, `WARNINGS.md` when present and `analysis-status.json`.** `empty_group` or `all_tied` yields an unavailable P value (`NA`). `underflow` means the numeric P value rounded to zero. Use `neg_log10_p` instead. Exit 3 (`SKIP3`) means the input is missing. Restore it before retrying. Exit 2 (`FAIL2`) means invalid data, incompatible options or another calculation failure. Check the diagnostic, fix the indicated problem and choose a new output directory. Failed analyses publish no comparison tables.

## Verify on synthetic data

Place [r006.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/PMC11549055.1.xml) under `SOURCE`. The verifier checks its SHA-256 and methods wording. All numerical inputs are synthetic. Independent enumeration uses direct pair comparisons for each relabeling. Untied exact tests and normal approximations use [SciPy Mann–Whitney U](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html), with SciPy ranksums as a separate check for disabled corrections. The checks include unequal group sizes, missing data, tied and invariant columns, both one-sided alternatives and the 60-observation boundary.

```sh
python -I -B -X utf8 docs/literature/cohort-ranks/verify.py --source SOURCE \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```

Use a compatible Python environment. Tested with NumPy 2.4.4 and SciPy 1.17.1.

See the [R006 comparison of 36 published contingency tables](cohort-ranks/R006.md) for the companion Fisher tests and discrepancies. The published summaries do not contain the individual ranks.
