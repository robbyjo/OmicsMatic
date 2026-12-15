# Survival analysis

Use `r-survival` to estimate survival probabilities and median survival times, compare groups, fit Cox models or select marker cutpoints. Supply a named tab-separated table, optionally gzip-compressed, and a new output directory. Code an event as **1** and right censoring as **0**. Use follow-up times in the same units as the requested landmarks. Run `java -jar omicsmatic.jar r-survival --help` for the full option list.

| Command | Inputs and method | Main results |
| --- | --- | --- |
| `km` | Optional group, confidence transform and landmark times | Kaplan–Meier estimates in `curve.tsv`, median survival in `medians.tsv` and numbers at risk in `risk.tsv` when `--times` is set |
| `logrank` | Group, optional strata and G-rho exponent | Overall test in `test.tsv`, observed and expected events, and covariance |
| `pairwise-logrank` | Group, log-rank or Peto–Peto weighting, and multiplicity adjustment | Group sizes, events, raw and adjusted P values in `pairs.tsv` |
| `cox` | Numeric covariates, optional strata, Efron or Breslow ties | Coefficients, hazard ratios, covariance and model log likelihood |
| `cutpoint` | Numeric markers and minimum group proportion | Selected cutpoints, candidate statistics and assigned low/high groups |
| `survfit-original` | R curves with optional grouping, weights, start times and confidence transform | Curve, risk sets, medians and confidence limits |
| `survdiff-original` | R G-rho test with one or more grouping fields and optional strata | Overall test, events by group and stratum, and covariance |
| `coxph-original` | R model with categorical variables, reference levels, interactions, weights or counting-process intervals | Coefficients, covariance, fitted or expanded predictors and package diagnostics |
| `km-plot-original` | R survival curve with `survminer` or `ggsurvfit` | `survival.pdf`, values plotted, curve, medians and risk-table data |

## Java commands

These examples assume one row per participant, follow-up in days, and columns for death, group, center, age and a marker. Replace `omicsmatic.jar` with the path to the executable JAR.

```sh
java -jar omicsmatic.jar r-survival km --input followup.tsv.gz --time days --event death --group group --times 30,90,365 --out km
java -jar omicsmatic.jar r-survival logrank --input followup.tsv.gz --time days --event death --group group --strata center --rho 0 --out overall
java -jar omicsmatic.jar r-survival pairwise-logrank --input followup.tsv.gz --time days --event death --group group --adjust BH --out pairwise
java -jar omicsmatic.jar r-survival cox --input followup.tsv.gz --time days --event death --covariates age,marker --strata center --ties efron --out cox
java -jar omicsmatic.jar r-survival cutpoint --input followup.tsv.gz --time days --event death --markers marker --minprop 0.25 --out cutpoint
```

A landmark risk set counts people still observed immediately before that time. Native Cox uses pre-encoded numeric covariates without an intercept. A successful fit uses all complete model rows. The manifest records how the likelihood check certified a finite maximum. The cutpoint procedure fits each marker separately and assigns observations equal to the chosen cutpoint to the low group. The search reports its selection statistic and candidate splits.

## Original R commands

Install `survival` and `jsonlite` in the library used by your chosen `Rscript`. For plots, also install `survminer` (default 0.4.9) or `ggsurvfit` (default 1.0.0). Use `--rscript PATH` to select the interpreter. `--expected-version` verifies the loaded survival release. The plotting options `--survminer-version` and `--ggsurvfit-version` select the expected plotting release.

```sh
java -jar omicsmatic.jar r-survival coxph-original --input followup.tsv.gz --time days --event death --covariates age,group --factors group --reference-levels group=control --ties efron --expected-version 3.7-0 --rscript Rscript --out r-cox
java -jar omicsmatic.jar r-survival survfit-original --input followup.tsv.gz --time days --event death --group group --conf-type log-log --out r-curves
java -jar omicsmatic.jar r-survival survdiff-original --input followup.tsv.gz --time days --event death --group group --strata center --rho 0 --out r-logrank
java -jar omicsmatic.jar r-survival km-plot-original --input followup.tsv.gz --time days --event death --group group --engine ggsurvfit --scale risk --show-ci true --risk-table true --out r-figure
```

For counting-process models, specify both `--start` and `--time`. Use `--na-action fail` to stop if a selected model field is missing. For a single terminal endpoint, the plotted risk is one minus survival. The original runtime records the fitted formula, R and package versions, sample counts, warnings and input digest in `runtime.json`. [R survival package](https://cran.r-project.org/package=survival)

## Cox contrasts and proportional-hazards checks

Both Cox commands accept `--contrasts contrasts.tsv` to test named linear combinations of fitted log hazard ratios. Use the columns `contrast`, `term` and `weight`. Terms must match names in `coefficients.tsv`. Each contrast is tested separately and reported in `contrasts.tsv` with Wald inference and hazard-ratio limits. Original Cox contrasts also require the R package multcomp. Its default expected version is 1.4-26. Select another installed release with `--multcomp-version VERSION`. For a family with simultaneous inference, use [multcomp](multcomp.md).

Set `--ph-test true` on `coxph-original` to run the original `cox.zph` diagnostic. `ph-test.tsv` gives the term and global tests. `ph-residuals.tsv` records the event-time residual output. R018 used the default KM transformation and tested its contrasts in separate calls. Fit a proportional-hazards model when requesting the diagnostic. The original test excludes models fitted with `tt()` time-transform terms.

## Warnings and skipped analyses

**Exit 3 (SKIP3)** means a required resource or compatible runtime is unavailable. Read the terminal message or `WARNINGS.md`, provide the named file or install the named package in the selected R library, then retry in a fresh output directory.

**Exit 2 (FAIL2)** means input validation, a model fit or upstream execution failed. Correct the reported problem before retrying. For a completed run with warnings, inspect `WARNINGS.md` before using the estimates. `analysis-status.json` records each run's status and exit code once the output directory is created.
