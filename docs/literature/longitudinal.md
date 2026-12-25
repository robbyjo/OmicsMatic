# Fit repeated measurements with nlme

Use `nlme` to fit Gaussian mixed models for a single grouping factor in Java. Each subject can have a random intercept, a random slope, or both with an estimated covariance. The command accepts unequal numbers of visits, keeps singleton subjects and preserves the order of observations, including repeat measurements at the same time.

**Check the random structure and the response scale before interpreting the fit.** Read `analysis-status.json` and any `WARNINGS.md`. Missing inputs and unidentifiable variance structures return `SKIP3` (exit 3). Restore the file, supply additional repeated measurements or simplify the random effects. Missing values, malformed columns and rank-deficient fixed designs return `FAIL2` (exit 2). Correct the data or design and retry in a new directory. The outputs use independent, equal-variance errors conditional on the subject effects. Nested groups, residual correlation structures, variance functions and nonlinear response models are outside this command.

## Design your own model

Use tab-separated text or gzip-compressed TSV. Start with `subject`, `time`, `response`, then include one column per numeric fixed effect. Supply a constant column to fit an intercept. Supply time again as a fixed column such as `day` to estimate the population time trend. Encode categories and interactions explicitly. Every observation must have complete finite measurements.

```text
subject	time	response	intercept	day
A	0	3.2	1	0
A	1	4.8	1	1
A	2	4.9	1	2
B	0	5.1	1	0
B	1	6.4	1	1
B	2	7.6	1	2
C	0	2.0	1	0
C	1	3.4	1	1
C	2	3.7	1	2
```

```sh
java -jar omicsmatic.jar nlme --input visits.tsv --random intercept --reduced intercept --out trend
```

The default is `--method reml`. Choose `--method ml` for maximum likelihood. The default random intercept corresponds to `~1|subject`. Use `--random slope` for `~0+time|subject` or `--random both` for `~time|subject`. A slope-only model fixes the random contribution at time zero to zero, so the time origin matters.

To compare nested fixed designs, supply a comma-separated proper subset of column names with `--reduced`. Both models use the same rows and random structure. The command fits both by ML for the likelihood-ratio test even when the main fit is REML. Compare `comparison.tsv` and `lrt.tsv` together. The chi-squared test uses the number of omitted fixed coefficients as its degrees of freedom. Do not use this test to select variance components.

| Output | How to use it |
|---|---|
| `fit.tsv` | Inspect sample size, number of subjects, parameter count, log likelihood, AIC, BIC and residual standard deviation. REML BIC uses the observation count minus the fixed rank. |
| `fixed.tsv` | Inspect the fixed estimates and t tests. The denominator degrees of freedom follow nlme's single-group strata for numeric designs. With ML the summary standard errors include the factor √(n/(n−p)). |
| `coefficients.tsv`, `covariance.tsv` | Use the estimates and unadjusted fitted covariance for joint contrasts. |
| `random.tsv`, `variance.tsv` | Inspect the random covariance, component variances and standard deviations. Review boundary warnings before drawing inferences. |
| `subjects.tsv` | Read the conditional random effects. The random slope is named `day` and uses the original time unit. |
| `observations.tsv` | Match by one-based input index. Marginal predictions include the fixed effects. Fitted values also include the subject effects. Residuals equal response minus fitted value. |

## Reproduce the P155 mouse analyses

The [article's growth-curve methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Sec34) refer to Figures 2c and 4e. The [released statistical scripts](https://github.com/igorchern/jclabcode/tree/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code) use different labels. The profiles below refer to the **script filenames**. The authors did not specify their nlme release.

**Skip the iterative bootstrap and lag search.** The scripts do not supply the paper's full left-truncation correction and iterative bootstrap. Fig3g uses the five deposited predictors. No search for new knots or imputation of truncated measurements occurs. These fits alone cannot substantiate the article's bootstrap-adjusted probabilities.

| Profile | Measurements / mice | Fixed design and response | Random effects | REML log likelihood |
|---|---:|---|---|---:|
| `fig2f` | 86 / 26 | Group, day and interaction on cube-root volume | Intercept | −119.791017 |
| `fig3g` | 179 / 47 | Five supplied columns on cube-root volume without an intercept | Correlated intercept and day slope | −218.187690 |
| `fig4a` | 54 / 19 | Four group-specific day slopes on log(1 + volume) | Day slope only | −56.867783 |

All three profiles require columns `subject time volume group` in tab order. Fig3g additionally requires `x1 x2 x3 x4 x5`. Preserve the released predictors and unshifted time. Supply the exact group names and all groups as in the generated tables. Within a study, a subject must stay in one group. Volumes must be nonnegative.

The native command needs only the JAR and input TSV. To regenerate the controls and study files, use Python 3.11 or later, R with nlme and an installed JDK. Substitute actual paths to the built JAR, Rscript and java if needed. Run from the repository root with new output directories.

```sh
python tools/literature/longitudinal/study.py --out reference
java -jar omicsmatic.jar nlme --profile fig2f --input reference/Fig2f.tsv --out two
java -jar omicsmatic.jar nlme --profile fig3g --input reference/Fig3g.tsv --out three
java -jar omicsmatic.jar nlme --profile fig4a --input reference/Fig4a.tsv --out four
python tools/literature/longitudinal/compare.py reference omicsmatic.jar checked
```

The [source checker](../../tools/literature/longitudinal/study.py) verifies the exact bytes of three R scripts and their three datasets. It runs the [reference formulas](../../tools/literature/longitudinal/reference.R) with the locally installed nlme package. The [comparison](../../tools/literature/longitudinal/compare.py) checks all eight explicit-design fits and six profile invocations, including probabilities, all covariance entries, predictions, subject effects, residuals and the Fig2f comparison. No individual measurement tables are bundled.

The [recorded checks](longitudinal/RESULTS.json) used R 4.6.1 and nlme 3.1-169. The four fixed designs fitted by ML and REML cover 810 observation-level predictions over the same 319 source measurements. The largest absolute difference in fitted values was below 2.2 × 10⁻⁷. The Fig2f comparison of group by day against day alone gave a likelihood ratio of 24.078754 with two degrees of freedom and P = 5.90697 × 10⁻⁶.

## Compare groups after fitting

Fig3g exports the first five columns of the authors' six-column contrast matrix. Fig4a compares each of the other three groups with Cas-9. Pass these tables to the [multcomp adapter](../multcomp.md) for simultaneous inference. This separate step requires R, multcomp, jsonlite and their dependencies. If installation is unavailable, skip the simultaneous tests and retain the model results.

```sh
java -jar omicsmatic.jar multcomp glht-original --coefficients three/coefficients.tsv --covariance three/covariance.tsv --contrasts three/contrasts.tsv --df 0 --seed 125 --out three-tests
```

Use `four` for the Fig4a inputs. Preserve the order of the exported contrast rows. The seed above belongs to the [project's earlier simultaneous-test check](multcomp/STUDIES.md). Review the integration error and keep the adjusted results separate from the individual t tests.

Both JARs completed all seven REML contrasts with multcomp 1.4-26 and mvtnorm 1.2-4, compared with the [earlier direct R controls](multcomp/PUBLIC-STUDY-RESULTS.json). The largest absolute difference in adjusted probabilities was below 6.81 × 10⁻⁹. This measures agreement between two runs with the same seed. The integration error estimates were approximately 0.00092 and 0.00072. R 4.6.1 warned that the temporary jsonlite 2.1.0 binary was built under R 4.6.2. Check dependency compatibility before repeating these tests on another system.
