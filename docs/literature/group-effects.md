# Group effects and signed significance

Use the native `r-stats` commands to compare a common mean with separate group means, test each coefficient against zero, or check existing coefficient summaries. No local R installation is needed for analysis.

**Use actual sample counts for inference.** Group membership can exceed the number of observations available for a trait. Check the counts for every stratum. The [R033 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/) illustrates how this affects even very small p-values.

## Fit observations

Given a TSV with columns `trait`, `cluster`, `beta` and `se`, run

```sh
java -jar omicsmatic.jar r-stats group-anova --input variants.tsv --strata trait --response beta --group cluster --se se --effects true --heatmap true --out fit
```

Each positive standard error supplies a prior weight of 1/SE². Alternatively use `--weight COLUMN` for existing precision weights. Omit both for an unweighted model. The program fits two Gaussian identity-link models to the same complete, positive-weight observations per stratum. `--strata` is optional. The default remains a comparison of nested means with an F test.

| Output | Interpretation |
| --- | --- |
| `anova.tsv` | Omnibus test of equality across groups, residual and null deviances, degrees of freedom and exclusions |
| `groups.tsv` | Sample counts, sums of weights, separate means and standard errors |
| `effects.tsv` with `--effects true` | Two-sided tests of the separate means against zero, 95% intervals and −log₁₀(p) |
| `pooled.tsv` with `--effects true` | Intercept-only fit with its own dispersion estimate and test against zero |

For N observations and K observed groups, estimated dispersion uses the residual mean square. Coefficient tests use Student's t with N−K degrees of freedom in the separate-means fit and N−1 in the common-mean fit. `--test Chisq` changes the omnibus test to a scaled deviance comparison. It leaves coefficient tests on the t reference when dispersion is estimated. With known variance, choose `--test Chisq --dispersion 1` or supply the justified scale. Fixed dispersion gives normal coefficient tests. See [R analysis of deviance](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/anova.glm.html).

R033 describes inverse-variance weighting of allelic effects and a deviance comparison. The exact test and dispersion settings are unresolved. The weighted controls here are synthetic. Do not reconstruct variant-level standard errors from rounded odds ratio intervals.

## Check coefficient summaries

```sh
java -jar omicsmatic.jar r-stats group-summary --input coefficients.tsv --reference t --heatmap true --out checked
```

Supply a tab-separated header with `stratum`, `group`, `n`, `estimate` and `se`. Use one row per group in each stratum. Provide all disjoint groups for the t calculation. It assumes a separate mean for each group, no other predictors and residual degrees of freedom equal to the sum of group counts minus K. Choose `--reference normal` only when a standard normal reference is appropriate. This command recomputes tests and intervals using the supplied standard errors. It cannot recover an omnibus test or the underlying observations.

Both commands accept `--heatmap true` for a matrix and a standalone SVG. For `group-anova`, also specify `--effects true`. The TSV entries are sign(estimate) × −log₁₀(p) for individual, unadjusted tests. Colors use the square root of the magnitude. The map preserves input order and distinguishes missing cells from zero. Keep within 200 strata and 50 groups. Read the exact `heatmap.tsv` values when comparing strongly associated cells. The sign depends on how you coded the outcome and effect allele.

**Warnings and failures.** Check standard error, `WARNINGS.md` when present and the row status before interpreting results. Exit 3 skips unavailable input. Restore the file and rerun in a fresh output directory. Exit 2 means you should check headers, identifiers, response values, weights, positive SEs and output location. Zero direct weights and incomplete rows in the raw fit are counted and omitted. Zero SEs cannot be converted to precision weights. Undefined coefficient tests retain their status and `NA` values. The summary command rejects duplicate rows and incomplete required fields. Neither command adjusts p-values for multiple testing.

## R033 published results

[Supplementary Tables 6, 7 and 9](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/) give cluster assignments, 296 coefficient triples for 37 traits and eight clusters, and overall cluster counts. The overall counts total 1,289. Applying them unchanged to all traits gives 1,281 residual degrees of freedom. None of the 296 calculated p-values agree with the published ones to an absolute tolerance of 10⁻⁸ on the −log₁₀ scale.

For the separate-means model with one residual variance per trait and unit weights, each group satisfies n × SE² = residual variance. The smallest cluster contains at most three variants. The [sensitivity check](../../tools/literature/group-effects/counts.py) enumerates its possible positive counts. For each candidate it calculates the other seven counts from squared SE ratios, allowing a rounding discrepancy of 10⁻⁷ of one observation. Each count must be positive and no larger than the matching cluster's assignment count. Estimates and p-values do not enter this calculation.

Exactly one count vector satisfies these conditions for each trait. Residual degrees of freedom range from 1,145 to 1,276. **All 296 p-values agree** under those inferred counts. The largest absolute difference on the −log₁₀ scale is below 6 × 10⁻¹³. For fasting glucose adjusted for BMI in the beta cell +PI group, the full-count calculation gives 4.5361 × 10⁻⁸¹. With 1,274 residual degrees of freedom it gives 5.1655 × 10⁻⁸¹, matching the table to the precision shown. The inferred counts depend on model assumptions. They cannot establish which observations were used. The plots use this project's color scale and order.

[Results and provenance](group-effects/RESULTS.json) include the full-count discrepancy, the separate sensitivity check and numerical comparison with R. The controls also check unweighted models, inverse variance from SE, explicit weights and both dispersion settings on generated observations in two strata.

## Repeat the comparison

Run these commands from the repository root with a new working directory named `checks`. Use the [original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx) or allow the extractor to download it with `--fetch`.

```sh
mkdir checks
python -B tools/literature/group-effects/study.py checks/source.xlsx checks/study.tsv --fetch
python -B tools/literature/group-effects/counts.py checks/study.tsv checks/inferred.tsv
Rscript --vanilla tools/literature/group-effects/reference.R checks/study.tsv checks/ref-full
Rscript --vanilla tools/literature/group-effects/reference.R checks/inferred.tsv checks/ref-inferred
python -B tools/literature/group-effects/compare.py omicsmatic.jar checks checks/verified
```

If Python, R or the source workbook is unavailable, skip this optional verification. Omit `--fetch` for an existing workbook. Compare the two sets of results in `checks/verified/summary.json`. Preserve both sets when reporting the sensitivity analysis.
