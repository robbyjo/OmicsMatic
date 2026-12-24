# Mixed models for incomplete visits and blocked experiments

Use `factorial mixed` for a continuous outcome and a random intercept shared by observations from the same subject or experiment. The command runs entirely in Java. Use [ordinary or complete repeated-measures ANOVA](factorial.md) for the other designs.

**Check the identifiers and missing visits first.** A subject identifier must represent the experimental unit. Do not match rows by position unless the source establishes that correspondence. Check why observations are missing. Dropout related to the unobserved outcome can invalidate the analysis. A successful fit cannot resolve this issue.

## A worked example

Save this illustrative UTF-8 tab-separated table as `visits.tsv`. Group A is fixed per subject. B is a categorical visit, even when labels are numbers. A missed visit may appear as `NA` or be absent. Do not use zero for a missed measurement.

```tsv
subject	A	B	value
c1	control	0	10
c1	control	7	11
c2	control	0	15
c2	control	7	18
c3	control	0	21
c3	control	7	23
c4	control	0	12
c4	control	7	NA
t1	treated	0	9
t1	treated	7	15
t2	treated	0	14
t2	treated	7	19
t3	treated	0	22
t3	treated	7	25
t4	treated	0	18
t4	treated	7	25
```

```sh
java -jar omicsmatic.jar factorial mixed --input visits.tsv --df kenward-roger --compare A-within-B --family joint --adjust holm-sidak --out fitted --no-config --no-log
java -jar omicsmatic.jar factorial mixed --input visits.tsv --compare A-within-B --posthoc observed-welch --adjust tukey --out observed --no-config --no-log
```

The first command fits the group-by-visit interaction, estimates both group differences using the fitted covariance and adjusts the two P values together. The second command fits the same fixed and random terms. Its follow-up comparisons use only observed independent groups at each visit. An omnibus interaction and a pairwise comparison answer different questions.

## Choose the experimental design

- **Matched visits** use `--design matched` by default. Each subject belongs to a single A level. Every observed subject contributes to the fit, including a subject measured once. A single A level gives a one-factor repeated analysis of B.
- **Crossed blocks** use `--design block`. Put an experiment ID in `subject` when the same experiment contains multiple groups. For a single fixed group factor, give B a constant label. Confirm that the experiment really is the random unit and the residual measurements are independent conditional on its intercept.
- Both designs require unique subject-by-cell keys, positive residual and block degrees of freedom, and at least one numeric observation per cell and subject. Resolve technical replicates outside this command according to the study protocol. A planned level absent from every input row cannot be detected. Factor order follows first occurrence. Limits are 256 fitted cells and ten million fixed-design entries.

The model fits one mean per A × B cell, an independent Gaussian random intercept per subject or block and a common residual variance by restricted maximum likelihood (REML). The implied within-block covariance has compound symmetry. Marginal means weight the levels of the other factor equally. Main-effect tests compare these marginal means. Interaction tests use differences of differences. For each factor the contrast basis compares every earlier level with the last. There is no imputation or Greenhouse–Geisser correction.

## Choose inference and follow-up tests

| Choice | Calculation |
| --- | --- |
| `--df satterthwaite` (default) | Analytic REML variance-ratio curvature, a separate denominator df for each contrast, and a Fai–Cornelius approximation for a multi-row test. |
| `--df kenward-roger` | Bias-adjusted fixed-effect covariance, adjusted denominator df and scaled F statistics, following [pbkrtest](https://github.com/hojsgaard/pbkrtest). |
| `--df legacy` | Common design-based denominator df. Start with observed rows minus fixed cells. Subtract the number of subjects minus the number of A levels, or the number of blocks minus one for crossed blocks. |
| `--boundary fail` (default) | Stop if the random intercept is singular under a requested data-based df method. Investigate matching and variance. Explicit `--boundary legacy` permits the design-based fallback and records a warning. |

[GraphPad documents](https://www.graphpad.com/guides/prism/latest/statistics/stat_denominator-df-mixed-model.htm) the legacy calculation and newer choices. Legacy inference can give misleading uncertainty with missing observations. The [mixed-model methods](https://www.graphpad.com/guides/prism/latest/statistics/stat_how-to-report-the-methods-used.htm) depend on the version and settings. The table above defines the Java procedures. No proprietary runtime is required or executed.

Select `--compare A`, `B`, `cells`, `A-within-B` or `B-within-A`. The default `none` fits only the model and omnibus tests. Cell indices follow `cells.tsv`, with A outermost and B varying fastest. Differences use the first level minus the second.

- The default `--posthoc model` uses the estimated covariance of the fitted means, including covariance terms in the variance of each difference. For simple comparisons, `--family separate` adjusts within each stratum. Use `--family joint` for a combined set of simple comparisons. Stratum labels are retained in both cases.
- `--posthoc observed-welch` requires matched subjects and `A-within-B`. It uses the observed group means, sample variances, at least two observations per cell and Welch degrees of freedom. With Tukey adjustment this is a Games–Howell calculation. This choice never changes the omnibus fit. It cannot account for dependence across visits.
- `--adjust tukey` uses the studentized range for all pairs within one set of means. It is approximate with correlated or unequal-precision estimates. A family containing only two means reduces to a two-sided t test. A joint family of separate strata requires another adjustment. With more than two levels the range calculation requires at least two denominator df.
- `--adjust sidak` and `bonferroni` adjust both P values and intervals. `holm` and `holm-sidak` use ranked step-down P values and **pointwise** intervals. Check dependence assumptions for Šidák. `none` leaves both pointwise. The default `--alpha 0.05` gives 95% intervals.

## Outputs and required actions

Inspect `model.tsv` for the actual method, variance estimates, log likelihood and singularity. Check `subjects.tsv` and `observed.tsv` for the matching and observed group summaries. `cells.tsv` reports fitted means and standard errors. `anova.tsv` contains the tested effects, numerator and denominator df, F, upper-tail probability and scale. A selected comparison adds `means.tsv` and `pairs.tsv`. The manifest records the options and input digest.

**Read WARNINGS.md and analysis-status.json.** For **SKIP3**, restore the missing input and check read access. For **FAIL2**, check duplicate or empty cells, the block definition, model rank, variance estimates, contrast family and options. Use a fresh output path. A skip or failure withholds the analysis tables. If installation is prohibited, skip the optional R reference check.

## Evidence from the catalog

The [catalog](catalog-20261224/README.md) records Prism use in 40 papers. The [source and comparison report](factorial-mixed/RESULTS.json) includes paragraph checks, differences, input hashes and quantitative controls. The procedures cover specific statistical operations.

- [P020](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/) describes time, treatment, their interaction and blocking by animal within treatment in Prism 10.4.1. We extracted five panels from the [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823405.1/41586_2025_9869_MOESM4_ESM.xlsx) and checked 294 group comparisons in [Supplementary Tables 1 and 3–6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823405.1/41586_2025_9869_MOESM1_ESM.pdf). The sheets lack a complete animal-ID mapping. The 140 anonymous columns are a working assumption for comparing Java to R. There are 1,120 observed measurements. No claim about the original animal-level estimates follows.
- [P151](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447110/) motivates the crossed-block control with a fixed genotype and random experiment. [P005](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823418/) motivates the Holm–Šidák option. The control data are simulated. [P034](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/) specifies corrected repeated ANOVA and Dunnett follow-up, which remain separate from this mixed fit.

### Published comparison audit

The supplement labels the comparisons Tukey. Using the observed-group Welch option with a studentized-range adjustment agreed with **282 of 294** published adjusted P values at displayed precision. Numeric P values were compared to four decimal places, with strict bounds for censored entries. Mean differences and confidence limits were compared to four significant digits. All 294 comparisons agreed on which side of 0.05 the value fell. In contrast, the model-based Tukey calculations under the column assumption agreed with only 11 adjusted P values and 262 of the 294 decisions per df method. These findings do not identify the authors’ original settings.

**Keep the discrepancies.** All 12 adjusted P discrepancies involve the second group of Figure 4e at days 18, 21, 23 and 25. The largest absolute difference is about 0.23247. The calculation from the spreadsheet gave 0.38933 for the second versus fourth group on day 23, while the table reports 0.6218. There was no recorded reason to modify an observation. Figure 4a uses a different time origin in the two sources. Figure 4d has different visit labels even after changing the origin. The checks compare by position and retain both labels. Do not assume matching time scales.

### Repeat the checks

The [Python verifier](../../tools/literature/factorial_mixed/verify.py) requires Python 3.11 or newer, openpyxl and pypdf. It verifies both original downloads by SHA-256. The [R reference](../../tools/literature/factorial_mixed/reference.R) uses lme4, lmerTest and pbkrtest. The local run used R 4.6.1 and issued build-version warnings for lmerTest, lme4 and Matrix built under R 4.6.2. Both Java packages were compared with the same numerical references. The tolerance for each checked value is 10⁻⁵ times the larger of one and the absolute reference value. Legacy checks cover the design df and unadjusted fit statistics. No licensed Prism comparison is implied.

```sh
python tools/literature/factorial_mixed/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --workbook P020.xlsx --supplement P020.pdf --out checks
```
