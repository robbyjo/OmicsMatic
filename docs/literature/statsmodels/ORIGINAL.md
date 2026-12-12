# Original statsmodels regression

Use `statsmodels fit` to fit a prespecified design to a tab-delimited table. OLS runs in Java by default. Pass `--python` to select an upstream OLS runtime. The binomial GLM, discrete Logit and GEE methods run in Python and check the installed statsmodels version before reading observations.

## Models and inference

| Method | Source fit | Inputs and interpretation |
| --- | --- | --- |
| `ols` | `OLS.fit(method="pinv")` | Continuous response, nonrobust covariance and Student t inference. R-squared follows the source model's constant detection. |
| `binomial` | `GLM.fit()` with the binomial family | Bernoulli response coded 0/1, logit link and IRLS. Optional positive integer frequencies count identical observations. |
| `logit` | `Logit.fit(method="newton")` | Bernoulli response, Newton maximum likelihood and model-based standard errors. |
| `gee` | `GEE.fit(cov_type="robust")` | Clustered observations with a Gaussian, binomial or Poisson response. Choose an independence or exchangeable working correlation. The defaults are Gaussian and independence. |

The worker returns the upstream estimates, standard errors, t or z statistics, two-sided p-values and 95% intervals. Binomial coefficients are log odds and Poisson coefficients are on the log scale. [OLS](https://www.statsmodels.org/v0.14.6/generated/statsmodels.regression.linear_model.OLS.fit.html), [GLM](https://www.statsmodels.org/v0.14.6/generated/statsmodels.genmod.generalized_linear_model.GLM.html), [Logit](https://www.statsmodels.org/v0.14.6/generated/statsmodels.discrete.discrete_model.Logit.fit.html), [GEE](https://www.statsmodels.org/v0.14.6/generated/statsmodels.genmod.generalized_estimating_equations.GEE.html)

## Running a fit

Supply a UTF-8 TSV or `.tsv.gz` with a unique header. Use finite numeric response and predictor columns. Encode categorical predictors in separate numeric design columns. A leading `const` is added by default. Omit `--predictors` for an intercept-only fit or use `--intercept false` for a design without an added intercept. `--by` fits each distinct label separately, in first-encounter order. `--group` identifies the correlated observations within each GEE fit. Supply a new output path for each command.

```sh
java -jar omicsmatic.jar statsmodels fit --method binomial \
  --input outcome-counts.tsv --response case --predictors exposure,age \
  --freq-weights count --by cohort --python /path/to/venv/bin/python \
  --reference-version 0.13.2 --out counts-fit

java -jar omicsmatic.jar statsmodels fit --method gee \
  --input repeated.tsv.gz --response count --predictors time,treatment \
  --group participant --family poisson --correlation exchangeable \
  --python /path/to/venv/bin/python --reference-version 0.14.5 --out repeated-fit
```

`coefficients.tsv` contains one row per term and model. `fit.tsv` records the number of source rows in each model, design rank, degrees of freedom, scale and available fit statistics. A weighted binomial fit counts each input row once in `nobs` and uses total frequency in its residual degrees of freedom. OLS supplies SSR and R-squared. The iterative methods supply solver convergence. `runtime.json` names the actual Python, statsmodels, NumPy, SciPy and pandas releases used.

## Installation and failure recovery

The four tested statsmodels releases are 0.13.2, 0.14.1, 0.14.5 and 0.14.6. On Linux x86-64 the comparisons used CPython 3.10.17, NumPy 1.24.4, SciPy 1.10.1, pandas 1.5.3 and patsy 0.5.6. Create a separate environment for each release you need. The complete binary URLs, sizes and SHA-256 checksums for these environments appear in [ORIGINAL-SOURCES.json](ORIGINAL-SOURCES.json).

```sh
python3.10 -m venv statsmodels-0.14.5
statsmodels-0.14.5/bin/python -m pip install --only-binary=:all: \
  statsmodels==0.14.5 numpy==1.24.4 scipy==1.10.1 pandas==1.5.3 \
  patsy==0.5.6 packaging==24.2 python-dateutil==2.9.0.post0 pytz==2025.2 six==1.17.0
```

- **SKIP3** means a prerequisite is unavailable. Restore the input or supply an interpreter with the requested release and its dependencies, then retry in a new directory. If your environment prohibits installation, retain the skip record.
- **FAIL2** records an invalid input or failed source fit. Read `WARNINGS.md` for the column, model or upstream exception. Check the design, binary coding, frequencies, within-group variation and cluster assignments.
- **Completed with warnings** retains the original fit and its warnings. Inspect separation, collinearity, nonfinite inference and the convergence field before interpreting results. The same separated Bernoulli data raised `PerfectSeparationError` on 0.13.2 and returned a warned estimate on all three tested 0.14 releases.
- A failure in any grouped fit publishes the analysis status and warning. Re-run the corrected models in a new output directory to obtain a complete set of estimates.

## Reproducing the software comparison

Run the packaged control suite once per release. It compares every coefficient field and model summary against direct Python calls in that interpreter, including rank-deficient OLS, repeated Bernoulli observations, clustered fits and source-specific separation behavior.

```sh
statsmodels-0.14.5/bin/python tools/literature/statsmodels/original_regression_controls.py \
  --jar /path/to/omicsmatic.jar --out control-0.14.5
```

The version-specific numerical results appear in [ORIGINAL-VALIDATION.json](ORIGINAL-VALIDATION.json). For paper P062, the deposited figure includes twelve observed mouse-level fractions. The exact GEE requires the authors' cell counts and model specification. The complete source audit and generation-pinned restoration commands appear in [ORIGINAL-P062.json](ORIGINAL-P062.json).
