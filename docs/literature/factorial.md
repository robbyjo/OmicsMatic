# Two-factor ANOVA, marginal comparisons and compact letters

For incomplete visits, crossed experiments or comparisons from a random-intercept model, see [mixed models and follow-up tests](factorial-mixed.md).

Use `factorial` on a complete, numeric table. The analysis runs in Java. Select the design from the study protocol before looking at significance. Record what makes an observation independent and how the rows were matched. Keep the input, command and output together.

**Check the exit code and read WARNINGS.md.**

* **SKIP3** means a required file is unavailable. Restore the named file and check read access. If a required dependency cannot be installed for the optional verification, leave that verification skipped.
* **FAIL2** means the analysis did not finish. Check the column names, unique identifiers, missing values, model specification and residual variance. For contrasts, check the covariance labels, symmetry and scale. Correct the input or options and use a new output directory. Never use a failed or skipped directory as an analysis result.
* Warnings also accompany successful runs. Confirm their assumptions. Each run records its status and input digests. No automatic imputation, outlier removal or subject matching takes place.

## Independent observations

Use a UTF-8, tab-separated file with header `id`, `A`, `B`, `value`. Each independent unit has a unique identifier. A and B are categorical, even if their labels look numeric. Level order is the order of first appearance. Do not create new identifiers to make repeated measurements look independent.

```sh
java -jar omicsmatic.jar factorial ordinary --input data.tsv --ss III --compare cells --adjust tukey --out fit
java -jar omicsmatic.jar factorial ordinary --input data.tsv --compare A-within-B --adjust sidak --out strata
java -jar omicsmatic.jar factorial ordinary --input balanced.tsv --model additive --compare B --out columns
```

Replace `omicsmatic.jar` with your executable JAR. Supply all factor combinations. The default model includes both main effects and their interaction. It requires positive residual degrees of freedom and variance. The additive model is available for balanced cells, including one observation per cell. It assumes zero interaction and tests only the main effects. Make that assumption explicit in any report.

| Option | Meaning |
| --- | --- |
| `--ss III` (default) | Test equality of marginal means, weighting levels of the other factor equally. The test accounts for unequal cell precision. |
| `--ss II` | Test each main effect after the other in the additive model. The full model supplies the error term when selected. |
| `--ss I` | Enter A first, then B, then the interaction. With unequal cell counts the result can depend on order. |
| `--compare none` (default) | Write only the ANOVA and observed cells. |
| `--compare cells` | Compare all fitted cell means in one family. |
| `--compare A` or `B` | Compare one set of equally weighted marginal means. Check whether the interaction makes averages misleading. |
| `--compare A-within-B` or `B-within-A` | Compare cell means separately within each level of the other factor. Multiplicity control is per family. |

`anova.tsv` reports sums and mean squares, F statistics, upper-tail probabilities, error terms and degrees of freedom. `cells.tsv` gives observed cell means and counts. The numerical method uses weighted QR on cell means for the additive projection and pooled within-cell residuals for full-model tests. The full model tests the interaction against the additive fit. Limits are 4,096 cells and 512 total factor levels.

## Repeated measurements

```sh
java -jar omicsmatic.jar factorial repeated --input matched.tsv --correction gg --out matched
```

Use `subject`, `A`, `B`, `value`. Each subject belongs to a single between-subject group A and has exactly one observation at each level of the within-subject factor B. Group sizes may differ. Incomplete blocks, duplicate observations and reuse of a subject across groups stop the analysis. Missing visits, additional nesting or multiple repeated factors require a different model.

The A test uses between-subject error. B tests the equally weighted marginal profile. B and A × B use pooled within-subject error. By default the Greenhouse–Geisser correction multiplies both degrees of freedom for those two tests by the estimated epsilon. `--correction none` assumes sphericity. In `anova.tsv`, `df` and `error_df` are uncorrected. `tested_df` and `tested_error_df` determine the reported p-value. Use [repeated-measures comparisons](repeated-comparisons.md) for paired or Welch follow-ups, separate or joint multiplicity correction, and the one-way design with only subject, B and value.

## Marginal means and comparison families

```sh
java -jar omicsmatic.jar factorial contrasts --input estimates.tsv --covariance covariance.tsv --df 48 --adjust tukey --out contrasts
java -jar omicsmatic.jar factorial letters --input adjusted.tsv --alpha 0.05 --out display
```

For fitted means, supply `level` and `estimate`. The covariance file begins with `level` and a column for each level. Row and column order must match the estimates. Supply a symmetric positive semidefinite covariance matrix with positive variance for every difference. Use the covariance of the estimates on the same fitted scale and a common finite residual df of at least two. This interface does not fit mixed models, infer degrees of freedom, transform links or support contrast-specific degrees of freedom.

For both ordinary and supplied comparisons, `means.tsv` gives the family and level keys. `pairs.tsv` gives first minus second, the standard error, degrees of freedom, t ratio, two-sided p, adjusted p and confidence limits. Standard errors use the variance of the difference, including its covariance term. Choose a family with 2 to 512 means. The default alpha is 0.05.

* `tukey` uses the studentized range for one family of all pairs. Its calibration is approximate for unequal precision and general correlated estimates.
* `sidak` uses the independence formula. Shared means induce dependence. `bonferroni` uses the number of comparisons in the family. `none` reports unadjusted comparisons and intervals.
* `letters` takes a separate, complete square matrix of already adjusted p-values. Label it like the covariance matrix, with a diagonal of 1. Each pair with p strictly below alpha must have disjoint letters. The remaining pairs must share a letter. **Sharing a letter does not establish equivalence.** This uses insert and absorb without sweeping. Limits on group count (256) and intermediate computation stop the run if the display becomes too large.

See the [GraphPad comparison choices](https://graphpad.com/guides/prism/latest/statistics/stat_multiple_comparisons_tab_2way.htm) and [emmeans contrast conventions](https://rvlenth.github.io/emmeans/articles/comparisons.html).

## Evidence and limitations

**P006 Figure 4g running duration has conflicting source data.** In the [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM12_ESM.xlsx), cells I2:O2 and I3:O3 contain identical values. They give a difference of 0 and an adjusted p-value of 1. The exported comparison on row 18 reports 15.67 and 0.0057. Twelve of the sixteen checked quantities in this sheet disagree. Retain the discrepancy and seek clarification before using this panel. Its running-distance sheet passed the same checks.

* [P006](https://doi.org/10.1038/s41586-024-08348-2) provides actual exported statistics. The verifier checks the first block in 1h as an additive model with comparisons across columns. It checks 2c, 3d and ten two-by-two worksheets in 4b–4g as full models with one family of cell pairs. These 13 analyses include 934 numeric observations. Of 215 published sums of squares, mean differences and adjusted p-values, 203 agree at the printed precision or inequality. All 12 exceptions are in the sheet identified above. This comparison does not establish that the study units were independent.
* [P062](https://doi.org/10.1038/s41586-026-10964-z) provides 140 and 95 entries from five trials in the left blocks of 5s and 5t. Matching each column across trials is an explicit test assumption. Both corrected and uncorrected models were compared with an independent R calculation. The original subject IDs and full analysis settings were unavailable.
* [P051](https://doi.org/10.1038/s41586-025-09807-0) contains five literal `n/d` entries in Figure 2F. The unmodified values must cause FAIL2 and leave no statistical table. No observations are silently discarded.
* [P005](https://doi.org/10.1038/s41586-025-09887-y) reports emmeans after a mixed model. The numerical comparisons cover estimated marginal means in fixed models and supplied correlated estimates. The original mixed-model run remains separate. [P054](https://doi.org/10.1038/s41586-025-09794-2) reports multcompLetters 0.1-10 at 0.05. The letter check uses controlled matrices, including the exact threshold.

## Reproduce the checks

Use Python 3.11 or later with [openpyxl](factorial/requirements.txt), R with emmeans and multcompView, and your executable JAR. The [offline verifier](factorial/verify.py) lists six workbook filenames, URLs and SHA-256 hashes in `sources()`. Download those unchanged files into one directory. [reference.R](factorial/reference.R) records installed versions. The Windows check used R 4.6.1, emmeans 2.0.5 and [multcompView 0.1-10](https://cran.r-project.org/src/contrib/Archive/multcompView/multcompView_0.1-10.tar.gz).

```sh
python docs/literature/factorial/verify.py --source workbooks --jar omicsmatic.jar --out report.json
```

The check compares 1,827 values across 41 tables with R and separately checks both letter displays. Maximum error scaled by max(1, absolute reference value) was below 5.46 × 10⁻¹⁰ on Windows. The R session reported locale warnings and cautioned about averaging over interacting factors. Review the interaction before using marginal estimates. The JSON report lists all differences from the publication separately under `workbook`. Passing the numerical checks does not resolve those discrepancies.
