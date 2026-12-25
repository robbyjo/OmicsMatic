# Count and right-censored survival models in Java

Use `gamlss` for the linear location and scale models below. These calculations run in Java without an R installation. The [P155 study](https://doi.org/10.1038/s41588-025-02389-7) and its [released code and data](https://github.com/igorchern/jclabcode/tree/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc) provide the examples. [Numerical comparisons](gamlss/RESULTS.json) cover the specified operations in `gamlss`, `gamlss.cens` and `survival`.

**Check `WARNINGS.md` and `fit.tsv` before interpreting results.** Use a fresh output folder for each command. If exit 3 (`SKIP3`) reports missing data, restore the input and check that each group has observed events and that there are more rows than parameters. If exit 2 (`FAIL2`) reports invalid data, rank deficiency or failed convergence, check the column names, count or event coding, scale and redundant terms. Discard incomplete outputs. Refit after correcting the problem.

## Choose a model

| Command | Data | Parameters |
| --- | --- | --- |
| `gamlss nbi` | Nonnegative integer count | Negative binomial type I with log mean and log dispersion. Variance is μ + σμ². |
| `gamlss poisson` | Nonnegative integer count | Log mean. Variance equals the mean. |
| `gamlss logno-rc` | Positive time and binary event indicator | Log time has mean μ and standard deviation σ. Model μ directly and log σ linearly. Median time is exp(μ). |

Supply a tab-separated table with a header and complete observations. Each modeled count group needs a positive count. For survival, event 1 means observed and 0 means right censored. Censored observations contribute the log upper tail probability. The event density includes the time transformation. Rows are independent with unit weights.

An intercept is always included. Use `--predictors X,Y` for numeric covariates and `--log-predictors days` for a positive covariate with an **estimated** slope on the natural log scale. Use `--id id` to retain a unique row identifier. The first observed level of `--group group` is the default reference. Use `--reference LEVEL` to select another. The scale model defaults to a constant. Use `--sigma-group true` or `--sigma-predictors X,Y` to vary it for NBI or lognormal survival. All other levels keep their order of first occurrence. Only supply `--refit-all true` when you need separate reference fits. Reciprocal comparisons share data and P values are unadjusted.

```sh
java -jar omicsmatic.jar gamlss nbi --input controls/Fig4b.tsv --response count --id id --group group --log-predictors days --refit-all true --out counts
java -jar omicsmatic.jar gamlss poisson --input controls/Fig4b.tsv --response count --id id --group group --log-predictors days --out caption
java -jar omicsmatic.jar gamlss logno-rc --input controls/Fig4c.tsv --response time --event event --id id --group group --sigma-group true --refit-all true --out survival
```

Substitute the path to your built JAR. To generate the example input files under `controls`, follow the reproduction instructions below.

## How to read the output

* `fit.tsv` lists the deviance, log likelihood, AIC, BIC, fitted parameter count, residual degrees of freedom and covariance method for each reference. Check `iterations.tsv` for convergence history.
* `coefficients.tsv` and `covariance.tsv` describe the primary fit. The covariance indices follow coefficient row order. `observations.tsv` contains fitted distribution parameters and, for survival, medians and survival probabilities at each supplied time. The two extra tables `refits.tsv` and `refitted-observations.tsv` include every reference when requested.
* Iterative Rigby–Stasinopoulos (RS) fitting alternates weighted QR updates with step halving. The absolute deviance change threshold is 0.001, with at most 20 outer cycles and 50 steps per inner fit. A halved step can leave fitted values different from the inverse link of the last weighted regression coefficients. Use the exported fitted values for prediction checks.
* Standard errors normally use the inverse observed Hessian with a numerical differentiation step of 0.001. If joint covariance fails, the warning identifies a per-parameter QR fallback. Cross-block covariances then remain unavailable. Review the per-coefficient degrees of freedom. **If NBI dispersion drops below 0.0001, refit using Poisson as a sensitivity analysis.** The density uses its Poisson limit for those rows. Ignore the raw log dispersion estimates. Dispersion tests are suppressed for that fit.
* The validated scope covers linear predictors, complete data and the three families above. Smoothing, random effects, arbitrary distributions, weights, left or interval censoring and full R formula syntax are outside scope. For counts above 10,000 and very small dispersions, subtraction of nearby digamma values can lose precision. Check such fits independently.

## Reproduce the P155 check

Use Python 3.10 or newer and a separate R installation for this optional verification. The checked environment used R 4.6.1 with gamlss 5.5-5, gamlss.dist 6.1-11, gamlss.data 6.0-7, gamlss.cens 5.0-7 and survival 3.8-6. Three Windows packages emitted build warnings for R 4.6.2. These versions document the verification environment. The authors did not pin them.

```sh
python -B tools/literature/gamlss/study.py --out controls --rscript Rscript
python -B tools/literature/gamlss/compare.py --reference controls --jar omicsmatic.jar --out comparison
```

The first command downloads and checks three R scripts and three data files against the pinned commit. It runs [reference.R](../../tools/literature/gamlss/reference.R) on the verified data. The downloaded plotting scripts are never executed. If prerequisites are missing, install the indicated packages in an approved R library or skip verification. If a checksum fails, inspect the source before retrying. Use only a complete `metadata.json` and a passing `comparison/summary.json`. The [comparison script](../../tools/literature/gamlss/compare.py) checks keys, fit statistics, coefficients, fitted rows, risk sets and log-rank results.

| Panel | Interpretation and limitations |
| --- | --- |
| 4b | The caption specifies Poisson. The script fits NBI to 40 mice with group and log days since injection. Both fits give deviance 104.256686. All four NBI reference fits reach the Poisson limit. R switched to QR. Its location tests use 35 degrees of freedom while the full model has 34 residual degrees of freedom. The four raw R dispersion tests are numerical artifacts. |
| 4c | Use the supplied right-censored survival object. Four times differ from raw days. In group order, 3, 8, 7 and 10 events were observed in groups of 10 mice. Group-specific location and scale give deviance 210.686656 after eight RS cycles. Independent groupwise lognormal maximization improves log likelihood by about 0.000652. The comparison targets the released model's stopping rule. The separate Kaplan–Meier check covers 32 time and group combinations. |
| 2e | The data contain 13 mice in each group. The metadata give 46 and 40. The released script uses all 26 observations as events in a log-rank test, giving χ² = 11.833333 on 1 degree of freedom and P = 0.000581798. The paper describes a Wilcoxon comparison. This check covers the script's test only. |

The two packages were compared with R on 12 fits, 72 estimable coefficient tests and 480 fitted rows. Repeated reference fits reuse the same mice. These checks do not reproduce the figures, correct for multiple testing or establish biological conclusions.
