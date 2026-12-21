# Prediction accuracy and paired score comparisons

[Study R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) reports r2redux for simulation comparisons and confidence intervals in the IBD subtype and cross-ancestry analyses. **Choose the statistic before looking at P values.** The article describes `r2_diff`, a comparison of squared correlations. The [authors’ PRSComparator.R](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/R/PRSComparator.R#L36-L96) calls `r_diff`, which preserves the direction of the scores. Two equally strong correlations of opposite sign have equal R² but very different signed values.

**If an analysis stops**, check the console, `analysis-status.json` and `WARNINGS.md` in the requested output directory. Exit 3 (SKIP3) means a required input, runtime or supported upstream operation is unavailable. Restore it or select an appropriate supported model. Exit 2 (FAIL2) means invalid arguments, invalid data or a failed calculation. Correct the indicated problem and use a new directory. No output directory is guaranteed for command-line errors. Never interpret either exit as a null result.

## Run in Java

Use the executable JAR, a fresh output path for each command and a tab-separated header. These commands expect a complete table named `scores.tsv` with columns `id`, `y`, `a`, `b` and `split`. Use one row per unique individual, align both scores and the outcome by ID in advance, and verify the phenotype and effect directions. For a binary outcome also supply `binary` coded 1/2. Only the named columns are read.

```sh
java -jar omicsmatic.jar r2redux var --input scores.tsv --outcome y --scores a --out accuracy --no-config --no-log
java -jar omicsmatic.jar r2redux diff --input scores.tsv --outcome y --first a --second b --out paired --no-config --no-log
java -jar omicsmatic.jar r2redux diff --input scores.tsv --outcome y --first a,b --second b --out nested --no-config --no-log
java -jar omicsmatic.jar r2redux compare --input scores.tsv --id id --outcome y --first a --second b --out continuous --no-config --no-log
java -jar omicsmatic.jar r2redux compare --input scores.tsv --id id --outcome binary --first a --second b --family binary12 --out binary --no-config --no-log
java -jar omicsmatic.jar r2redux combine --input scores.tsv --id id --outcome y --first a --second b --split split --out held --no-config --no-log
java -jar omicsmatic.jar r2redux summary --rsq 0.121579575077633 --n 250629 --out aggregate --no-config --no-log
java -jar omicsmatic.jar r2redux replicates --input replicates.tsv --out medians --no-config --no-log
```

* **Accuracy.** `var` takes one or more comma-separated predictors. It writes `r2_var.tsv` with unadjusted R² for an intercept model, variance, likelihood-ratio and R²-based P values, and the package’s 95% interval. With one score, `correlation.tsv` separates Pearson’s test from the R²-based test. `summary` uses an already fitted R², row count and optional `--predictors` (default 1). `--nv` defaults to the row count for variance calculations. The likelihood ratio uses the actual model size and row count. For s = R² and h = (1 − s)² / nv, the variance is 2h(kh + 2s). The interval uses one degree of freedom even with k predictors. Java evaluates noncentral quantiles using the squared shifted normal distribution. Bounds can extend outside [0, 1] and are preserved.
* **Differences.** `diff` reports first minus second. For two single scores, `r2_diff.tsv` and `r_diff.tsv` contain the squared and signed results. Use `p.nonnested` for the paired squared comparison. The additional `p.nested` and `p.LRT` fields follow upstream ordering and can equal one in the reverse direction. For a two-score model versus one constituent, only `r2_diff.tsv` applies. Its `var` column is the smaller model’s variance. One-tail columns halve P regardless of the observed direction. Check your prespecified alternative. Both `var` and `diff` require finite complete inputs. Remove missing-value codes first, including −9. Constant columns, singular models and perfect fits can invalidate inference.
* **Study comparison.** `compare` omits −9 outcomes and literal NA scores. `comparison.tsv` reports signed `r2redux_p` plus two likelihood-ratio tests. `LRT_p_PRS1` tests adding the second score to the first. `LRT_p_PRS2` tests adding the first to the second. Models include an intercept. Use `binary12` for logistic likelihoods. Correlations for binary outcomes remain on the observed scale.
* **Validation and test.** For the [posted combination script](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/R/PRSLinearComb_r2redux.R), label each row `validation` or `test`. Supply complete, prealigned profiles. The command scales both scores over all rows, excludes −9 outcomes, scales the remaining outcome, fits no-intercept OLS on validation rows and evaluates the prediction on test rows in input order. See `coefficients.tsv`, `predictions.tsv` and the accuracy tables. **The study preprocessing uses test data.** For independent prospective evaluation, estimate transformations on training data alone. This reproduction does not compute ROC curves, AUC or DeLong tests.
* **Replicates.** Stack the three comparison P columns with an additional `comparison` label. Within each label and column, `replicates` replaces literal NA by the mean before finding the median. `medians.tsv` gives −log10 of the median signed-test P and the PRS2 minus PRS1 difference in −log10 median LRT P. Check warnings for entirely missing groups, zero medians or undefined differences.

## Run the original R package

Install [r2redux from CRAN](https://cran.r-project.org/package=r2redux) or use a matching [archived source](https://cran.r-project.org/src/contrib/Archive/r2redux/) in a separate R library. Provide the exact version. The command checks the loaded package and never installs it. Use `--library DIR` and `--rscript PATH` if the defaults do not select that environment.

```sh
java -jar omicsmatic.jar r2redux original --function r_diff --version 1.0.18 --input scores.tsv --outcome y --first a --second b --out upstream --no-config --no-log
```

`original.tsv` preserves the package’s named values for `r2_var` (omit `--second`), `r2_diff`, `r_diff`, `r2_beta_var` and `r2_enrich_beta` (supply `--expected` in [0,1]). Supply complete data. The adapter supports releases 1.0.15, 1.0.17 and 1.0.18. The paper gives no exact release. For opposite signs, 1.0.17 reports absolute individual correlations while its contrast uses the signs. Java follows 1.0.18. Versions 1.0.17 and 1.0.18 leave `p2` undefined for two-against-two and disjoint two-against-one `r2_diff` models. The adapter skips these. Version 1.0.15 has a different output schema. Never change a model or package version silently.

## Verification and limits

The [study height estimates](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/AJHG.sh#L191-L197) provide two aggregate checks. With n = nv = **250,629 inferred from the bounds**, Java reproduces both printed intervals to within 2 × 10⁻¹¹. Substituting the full 251,262 gives different bounds. The R reference emits nonconvergence warnings while evaluating the large noncentral quantiles. Check the published bounds independently. These comparisons use aggregate numbers and public package or generated controls. Individual study records, full simulation panels and cohort outcomes were not reproduced.

| Printed R² | Lower 95% | Upper 95% |
|---|---|---|
| 0.121579575077633 | 0.119190069286422 | 0.123986577115622 |
| 0.121791494405450 | 0.119400474248912 | 0.124200002367310 |

To repeat the differential checks, use Python 3.11+, Rscript, the three installations under `LIBS/rlib-1.0.15`, `LIBS/rlib-1.0.17` and `LIBS/rlib-1.0.18`, and the [pinned median script](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/R/medianator_lrt.R). The [checker](../../tools/literature/r2redux/compare.py) runs the [R controls](../../tools/literature/r2redux/oracle.R) in a temporary directory.

```sh
python tools/literature/r2redux/compare.py --jar omicsmatic.jar --libs LIBS --medianator medianator_lrt.R --out comparison.json
```
