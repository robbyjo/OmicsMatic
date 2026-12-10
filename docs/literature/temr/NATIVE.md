# TEMR conditional Mendelian randomization

`temr fit` estimates an exposure effect on an outcome in each target population using independent genetic instruments shared with the other populations. P177 used European-ancestry GWAS summaries as auxiliary data for analyses in East Asian, African and Hispanic populations. Its supplemental Table S9 supplies correlation matrices for 79 of 80 possible biomarker–disease pairs. Java requires an explicit choice of the published equations or the original R package convention. [P177 and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) · [Author package](https://github.com/hhoulei/TEMR/tree/6566f33527c6e575aaced2840518c1a11aaa2957)

```sh
java -jar omicsmatic.jar temr fit --instruments shared.tsv.gz --populations EAS,AFR,HIS,EUR \
  --convention paper --rho rho.tsv --out paper-fit
java -jar omicsmatic.jar temr fit --instruments shared.tsv.gz --populations EAS,AFR,HIS,EUR \
  --convention package-0.1.0 --rho rho.tsv --out package-convention-fit
```

To rank exposure associations and select variants using a target-population LD panel, run `temr select-instruments`. [Instrument preparation](PREPARATION.md)

## Supply one exposure–outcome pair

The tab-delimited input has columns `snp`, `population`, `effect_allele`, `other_allele`, `beta_x`, `se_x`, `beta_y`, `se_y`. Use independent instruments and consistent exposure and outcome units across populations. Both coefficients refer to the same forward-strand effect allele. Each population needs one finite record per SNP, nonzero exposure coefficients and positive standard errors. Use uppercase DNA alleles. Before running TEMR, harmonize strand and allele orientation. The `--populations` order identifies the targets first and the auxiliary last. Each target is conditioned on **all** other populations, including other targets. SNP order follows first appearance in the input.

Optional `--rho` names a tab-delimited square correlation matrix. Its top-left header is `population`. Its row and column labels must follow the declared order. Supply a symmetric positive-semidefinite matrix with a unit diagonal. Omitting `--rho` estimates correlations from the instrument ratios under the selected convention. A P177 S9 correlation belongs to its specific exposure–outcome comparison and instrument set. SNP-level exposure and outcome coefficients are still needed.

## Select the convention

The default `--pleiotropy test` fits separate regressions in each population, weighting by inverse outcome variance. IVW fits a slope through the origin. Egger fits an intercept and slope to the supplied signed exposure coefficients. Coefficient uncertainties use the fitted residual variance and Student t distribution. An intercept P < 0.05 selects the Egger slope as the population effect. Otherwise the IVW slope supplies the effect.

Let x and y denote a SNP’s coefficients, sₓ and sᵧ their standard errors, and r the ratio after any pleiotropy correction. Its second-order delta variance is v = (sᵧ² + r²sₓ²)/x². The per-SNP covariance is DρD with the following diagonal scales.

| Convention | Uncorrected ratio | Ratio after significant Egger intercept | Scale in D | Value used to estimate correlation |
| --- | --- | --- | --- | --- |
| `paper` | y/x | Fitted Egger slope, substituting Eq. 13 into Eq. 11 | √v | r/√v |
| `package-0.1.0` | y/x | Fitted Egger intercept, from the package adjustment | v | r/v |

For target T and all remaining populations A, the adjusted ratio is rT − VTA VAA⁻¹(rA − bA). Its conditional variance is VTT − VTA VAA⁻¹VAT. Java solves the scalar Gaussian likelihood directly. The target estimate is the inverse-conditional-variance-weighted mean of the adjusted ratios. Its standard error is the square root of inverse total information. The likelihood-ratio test at zero uses (beta/SE)² and a one-degree-of-freedom χ² upper tail. These uncertainties hold the auxiliary effects and correlations fixed. `lr_chisq` is the positive statistic. `signed_package_stat` has the opposite sign, as returned by the original R function. The direct R command runs the original optimizer. [Published Eqs. 1–15](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) · [Original R interface](https://github.com/hhoulei/TEMR/blob/6566f33527c6e575aaced2840518c1a11aaa2957/man/TEMR.Rd)

## Check estimation warnings

**Two instruments leave no residual degrees of freedom for the Egger intercept test.** A correlation estimated from two instrument ratios is typically ±1 and can make the conditional model deterministic. Java retains the regression diagnostics and marks unavailable target estimates. When a no-pleiotropy model was prespecified, `--pleiotropy none` uses IVW throughout. A separately supplied correlation can make this two-SNP model estimable. The run manifest records both choices.

**Rank and rounding affect inference.** The paper convention standardizes auxiliary ratio residuals by their Wald standard errors and solves the auxiliary correlation matrix. This expresses the same conditional Gaussian likelihood in units where differences in Wald standard errors cannot cause a spurious rank failure. Singular auxiliary correlations still make the fit unavailable. The package convention applies the original pseudoinverse cutoff of √machine epsilon to the covariance block, so its effective rank can depend on the relative scales. A numerically zero or negative conditional variance makes the target unavailable. For a correlation table rounded to d decimal places, use `--rho-decimals d`. For k populations, independent entrywise rounding can perturb an eigenvalue by at most (k−1) × 0.5 × 10⁻ᵈ. If the smallest eigenvalue lies within that bound of zero, Java marks the full-rank model unresolved. A more negative eigenvalue fails validation. The calculation preserves the supplied matrix. Supply higher-precision estimates to resolve such fits.

- `temr.tsv` reports conditional beta, conditional-likelihood SE, both statistic signs, P, log P and status for each target.
- `population-estimates.tsv` records the IVW and Egger regressions and the selected estimator, including the auxiliary population.
- `ratios.tsv` reports raw and adjusted Wald ratios, delta variances and covariance scales. `correlations.tsv` records every labeled correlation and its source.
- `conditional.tsv` reports each calculated adjusted ratio, conditional SD and auxiliary rank. Check the target’s final status before interpreting a partial table.
- Missing inputs produce **SKIP3**. Restore the indicated file or runtime. Malformed grids, inconsistent alleles, invalid rho, nonfinite inputs and unknown options produce **FAIL2**. Correct the named input and retry in a new output directory.

## Validation on published correlations

Both conventions were evaluated on every correlation matrix in P177 Table S9 using the same 32 generated instruments across four populations. All 420 regular target results matched independently fitted R regressions for beta, SE, the likelihood-ratio statistic and log P. Nine matrices left 54 target results unresolved at their reported precision. On all 210 regular package-convention targets, the original R optimizer and Java agreed within 3.42 × 10⁻⁹ for beta. The original returned six estimates and 21 errors for the other 27 package-convention targets. [All 79 matrix checks and numerical tolerances](NATIVE-S9-FINAL.json) · [Individual original outcomes on the generated panel for the nine unresolved matrices](S9-UNRESOLVED.tsv)

On the original R 4.3.2 fixtures, Java reproduced 300 single-population regression fields. The comparison records all returned values and failures for the authors’ simulations, optimization methods and limiting cases. [Original and native numerical results](NATIVE-ORIGINAL-FINAL.json)

The published P177 tables provide target estimates, P-values, counts and correlations. Exact per-comparison harmonized SNP-level inputs remain unavailable. [Study evidence](PAPERS.md) · [Original execution](ORIGINAL.md) · [Package verification](BUILD.json)
