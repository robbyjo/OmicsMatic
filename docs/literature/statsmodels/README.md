# Regression with statsmodels

Use `statsmodels fit` when the observed response and design are available. Use `statsmodels summary` when a publication supplies test statistics. Both commands write a manifest and warnings alongside their tables.

| Command | Inputs | Output |
|---|---|---|
| `fit --method ols` | A quantitative response and numeric predictor columns | Native unweighted OLS estimates, nonrobust standard errors, t tests, 95% intervals, residual sum of squares and R² |
| `fit --method binomial` | A binary response, numeric predictors and optional positive integer frequencies | Original statsmodels binomial GLM with logit link and default IRLS |
| `fit --method logit` | A binary response and numeric predictors | Original statsmodels discrete logistic regression with Newton iteration |
| `fit --method gee` | Numeric response and predictors, and a cluster identifier in `--group` | Original GEE estimates with robust standard errors, Gaussian, Poisson or binomial family, and independence or exchangeable working correlation |
| `summary` | Published term statistics and their reference distributions | Two-sided p-values and, when the estimate and standard error are supplied, 95% confidence intervals |

## Running an analysis

Supply a tab-delimited file with one observation per row. A header is required. Gzip is supported. Predictor order follows `--predictors`. Code categorical predictors explicitly, documenting the reference category. Omit `--predictors` to fit an intercept alone. Request `--intercept false` for a model through the origin. An optional `--by` column fits each group separately. A GEE cluster identifies correlated observations *within* a fitted group.

```text
java -jar omicsmatic-0.4.1.jar statsmodels fit --method ols --input observations.tsv --response trait --predictors dosage,age --by stratum --out ols-results
java -jar omicsmatic-0.4.1.jar statsmodels fit --method binomial --input counts.tsv --response enrolled --predictors exposed --freq-weights count --python /path/to/python --reference-version 0.14.6 --out binomial-results
java -jar omicsmatic-0.4.1.jar statsmodels fit --method gee --input clustered.tsv --response outcome --predictors time --group participant --family gaussian --correlation exchangeable --python /path/to/python --reference-version 0.14.5 --out gee-results
java -jar omicsmatic-0.4.1.jar statsmodels summary --input published-terms.tsv --out term-results
```

For a binomial count table, provide one row per outcome (0 or 1) and predictor pattern, with its observed frequency. The upstream GLM reports the number of supplied rows in `nobs` and uses the frequencies for its effective residual degrees of freedom. For `summary`, supply `model`, `term`, `statistic`, `distribution` and `df_resid`. Use `t` with known residual degrees of freedom or `normal` for a z statistic. A blank normal df field is valid. Supply both `estimate` and `std_error` to calculate an interval.

The original runtime also supports OLS via `--python`. Select the exact upstream version with `--reference-version`. The validated releases are 0.13.2, 0.14.1, 0.14.5 and 0.14.6. The default is 0.14.6. If installation is permitted, a compatible private environment can be prepared using Python 3.10 and the following example. Substitute the version that the study requires.

```sh
python3.10 -m venv stats-env
stats-env/bin/python -m pip install "numpy==1.24.4" "scipy==1.10.1" "pandas==1.5.3" "statsmodels==0.14.6"
```

## Warnings and required actions

| Status | What to do |
|---|---|
| **SKIP3 — missing input or runtime** | Restore the input, or supply `--python` pointing to a compatible interpreter with the exact requested statsmodels release. When installation is unavailable, record the analysis as skipped. |
| **FAIL2 — invalid design, response or upstream fit** | Read the model-specific diagnostic. Check response coding, frequencies, finite predictor values, separation and cluster membership. Correct the input or model and rerun into a fresh directory. |
| **Rank deficiency or ill conditioning** | Inspect collinearity, units and coding. The Java pseudoinverse returns a minimum-norm solution. Individual coefficients of linearly dependent terms have no unique interpretation. Use `--python` with the paper's version to assess numerical sensitivity. |
| **Separation, nonconvergence or undefined inference** | Review the upstream warning and convergence flag before interpreting results. Perfect separation can produce a fit error or retained estimates with warnings depending on the upstream release. Check residual df before reporting p-values or limits. |
| **Published summaries only** | Keep rounding uncertainty, unavailable denominators and any assumed residual degrees of freedom visible. Repeating participant-level regression requires the observed design and appropriate access. |

## Numerical checks

The Java least-squares solver follows statsmodels' unscaled SVD pseudoinverse, including separate thresholds for coefficient estimation and reported rank. The comparisons include an ill-conditioned multivariable regression, a simple calibration and a regression through the origin. All 32 NIST certified fields agreed within their prespecified tolerances. Six further designs exercise implicit intercepts, collinearity, rank cutoffs, wide matrices, intercept-only fits and a zero predictor. [Numerical results](NIST-VALIDATION.json) · [Versioned references and restore locations](NIST-REFERENCES.json) · [Comparison script](../../../tools/literature/statsmodels/qualify_ols.py)

## Results on public study data

| Paper | What the public material supports |
|---|---|
| P084, blood traits | All 33,543 reported term p-values agree at publication precision under the documented full-rank assumption. [Study results](P084.md) |
| P240, biobank enrollment | All 183 odds ratios and their 95% interval endpoints fall within the feasible ranges. Thirty-eight contrasts allow multiple count tables. Two p-values remain outside the comparison tolerance after the categorical-model check. The article does not report a statsmodels release. The comparison used 0.14.6. [Study results](P240.md) |
| P194, polygenic risk | The reported nominal decisions agree with all 178 available 90% intervals. Java and original OLS also agree in a separate descriptive analysis of 66 pairs of published slopes. [Study results](P194-STUDY.md) |
| P246, CASR | The public tables distinguish adjusted logistic effect directions from SKAT-O association tests for 1,020 phenotypes. Individual designs are required to repeat the fits. [Study results](P246-STUDY.md) |
| P062, excitatory-cell counts | Two source-data panels contain twelve fractions. The fitted cluster design and denominators are still needed to reproduce the paper's GEE. [Original regression methods](ORIGINAL.md) |
| P009, spatial aging | The paper lists the library and attributes its named rank and correlation tests to SciPy. [Article attributions](../numerical-package-review/README.md) |

[Packaged upstream commands and validation](ORIGINAL.md) · [Reviewed roles and paper versions](../numerical-package-review/README.md)
