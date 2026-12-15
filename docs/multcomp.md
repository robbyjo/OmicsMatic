# Simultaneous contrasts with R multcomp

Use `multcomp` for two-sided comparisons that belong to the same family. The original R package calculates single-step adjusted P values and simultaneous confidence intervals from the joint distribution of the contrast estimates. The submission order and shared covariance matter. [R documentation for simultaneous tests and intervals](https://search.r-project.org/CRAN/refmans/multcomp/html/methods.html)

## Compare treatment groups with a control

Supply individual measurements in a TSV, one row per observation. Select a numeric response, a group column and the exact label of the reference group. This command fits a one-way model and applies Dunnett’s treatment-versus-control contrasts.

```sh
java -jar omicsmatic.jar multcomp dunnett-original --input measurements.tsv --response value --group arm --control vehicle --confidence 0.95 --seed 1 --out dunnett
```

P087 used Dunnett comparisons for a one-way model. For a group comparison, supply the original independent experimental units and the appropriate control level.

## Test contrasts from a fitted model

Supply three tab-separated tables with named terms. The covariance input represents the fitted coefficients’ complete joint covariance matrix. Include off-diagonal entries, including explicit zero values, and both halves of a symmetric matrix. Each contrast is a weighted sum of coefficient estimates.

| File | Required columns | Meaning |
| --- | --- | --- |
| Coefficients | `term`, `estimate` | One row for each model coefficient |
| Covariance | `row`, `column`, `covariance` | One entry for every pair of named coefficients |
| Contrasts | `contrast`, `term`, `weight` | One row per specified coefficient weight in each named contrast |

For example, the contrast below estimates the difference of two fitted coefficients.

```tsv
contrast	term	weight
PMK-BK	classPMK	1
PMK-BK	classBK	-1
```

```sh
java -jar omicsmatic.jar multcomp glht-original --coefficients coefficients.tsv --covariance covariance.tsv --contrasts contrasts.tsv --df 0 --out comparisons
```

A zero `--df` uses the joint normal reference distribution. A positive residual degrees of freedom uses the joint t distribution. P155 used joint Wald contrasts. The R018 authors tested individual contrasts in separate calls. To reproduce that design, provide a separate contrast family for each call. A single joint call applies simultaneous adjustment across every supplied contrast.

## Runtime and results

Install `multcomp` and `jsonlite` in the library loaded by your `Rscript`. Select an interpreter with `--rscript PATH`, and verify the installed multcomp release with `--expected-version VERSION`. Set `--seed` for reproducible numerical integration on a given runtime. The defaults are seed 1 and 95% confidence. Each run requires a fresh output directory.

`comparisons.tsv` contains one row per contrast with estimate, standard error, statistic, adjusted P value and simultaneous lower and upper limits. `runtime.json` records the upstream version, settings, sample or model information, input digests and warnings.

**SKIP3 (exit 3)** identifies an unavailable executable, package, requested version or required input file. **FAIL2 (exit 2)** identifies an invalid input, model or upstream fit. Follow the diagnostic in the terminal or `WARNINGS.md` and rerun in a fresh output directory. A failed or skipped analysis publishes diagnostic files without estimates. [Survival commands](r-survival.md)
