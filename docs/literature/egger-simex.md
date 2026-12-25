# MR-Egger sensitivity to exposure measurement error

The native Java command reports both I²GX diagnostics and estimates the MR-Egger intercept and slope using simulation extrapolation (SIMEX). For one exposure and outcome, prepare independent variants harmonized to the same effect allele. Check ancestry, LD, sample overlap, instrument selection and units before interpreting any result. This step assumes independent exposure measurement errors. It does not adjust for overlap, correlated instruments or violations of the InSIDE assumption.

## Run a sensitivity analysis

Supply a tab-separated file with one row per variant. The following five columns are required.

```tsv
variant_id	beta_exposure	se_exposure	beta_outcome	se_outcome
A	0.04	0.01	0.17	0.01
B	-0.07	0.01	-0.07	0.01
C	0.08	0.01	0.17	0.01
D	0.09	0.01	0.11	0.01
E	0.12	0.01	0.33	0.01
```

Use distinct IDs, positive standard errors, finite effects and at least three instruments. Supply both `effect_allele` and `other_allele` if recording allele labels. The example is synthetic. Negative exposure effects reverse both signs once. A zero exposure effect retains the outcome sign. Do not reorient after adding noise.

```sh
java -jar omicsmatic.jar mendelian-randomization egger-simex --input harmonized.tsv --out sensitivity --seed 1 --simulations 1000
```

The default `--policy always` runs SIMEX at every strength. Defaults are 100 simulations per positive lambda, seed 1, `--lambda 0.5,1,1.5,2`, `--fit quadratic`, `--variance-fit quadratic` and `--alpha 0.05`. Either polynomial can be changed to `linear`. The independent variance fit remains quadratic unless specified. Use at least two distinct positive levels for quadratic extrapolation, at least one for linear and at least two simulations per level. Use a new output directory for each seed or model.

* `diagnostics.tsv` gives the two exposure Q and I² values, decision and count with marginal F below 10. The session manifest records the input digest, orientation count and run settings.
* `path.tsv` contains the fit at zero and the mean coefficients and corrected covariance at each positive noise level in input order. The SIMEX zero row uses the fitted residual variance. The ordinary-only branch uses a variance floor of one.
* `results.tsv` reports the selected intercept and slope, signed variances, covariance, standard errors, t tests with n−2 degrees of freedom and two-sided t intervals. For SIMEX these values are extrapolated to lambda −1.
* **Read WARNINGS.md and analysis-status.json before use.** A suppressed analysis writes diagnostics only. A negative extrapolated variance leaves the corresponding uncertainty, test and interval unavailable. Inspect the curve, try independent seeds and report instability. Avoid joint inference with an indefinite covariance. Exit 3 means a required file is unavailable. Restore it before retrying. Exit 2 means check inputs, rank and options, then use a fresh directory. Running the Java method requires no R installation.

## Match the statistical procedure

Following [Bowden et al.](https://doi.org/10.1093/ije/dyw220), let x be the absolute exposure effect and sx and sy the exposure and outcome standard errors. For values u with errors s compute the inverse-variance weighted mean and Q = Σ((u − mean)/s)². I² = max(0, (Q − n + 1)/Q), with zero for Q = 0. The `gx` definition uses (x, sx). The `weighted` definition uses (x/sy, sx/sy). The latter can change which branch runs. Neither Q is the outcome residual heterogeneity statistic.

The fitted regression always uses outcome weights 1/sy². At each positive lambda a simulation adds √lambda × Z × sx to x and holds the outcomes and weights fixed. The R-compatible Mersenne-Twister and Inversion stream advances by lambda, simulation and row. Preserve all three orders. Following [simex 1.8](https://github.com/cran/simex/blob/1.8/R/simex.R), the variance path subtracts the sample covariance of replicate coefficients from their mean within-fit covariance. The fits include the unperturbed point. Java rejects rank-deficient regressions and extrapolation designs with condition number at least 10⁷. The implementation covers weighted linear regression with one error-prone exposure and the jackknife variance method.

## P125 and the reported selection rule

[Shorter et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695632/) report withholding MR-Egger below 0.6 and applying SIMEX between 0.6 and 0.8. The following command uses the exposure-only definition as an explicit analysis choice.

```sh
java -jar omicsmatic.jar mendelian-randomization egger-simex --input harmonized.tsv --policy p125 --i2 gx --out sensitivity-gx
java -jar omicsmatic.jar mendelian-randomization egger-simex --input harmonized.tsv --policy p125 --i2 weighted --out sensitivity-weighted
```

Both endpoints are included by convention. Above 0.8 the ordinary branch uses the [TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.16/R/mr.R) residual standard error floor. The paper leaves the exact selection statistic, endpoint conventions and simulation settings unresolved. The separate MR-PRESSO analysis and adjustment across outcomes require their own steps.

**The published row selection cannot be reconstructed from the reported field alone.** We checked all 501 rows of [Supplementary Table 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695632.1/41588_2025_2396_MOESM4_ESM.xlsx). If `Isq_max` governed selection, the rows would disagree with the methods. The field's construction is uncertain. No pair was on a boundary.

| Reported Isq_max | Ordered pairs | Ordinary rows | SIMEX rows |
|---|---:|---:|---:|
| Below 0.6 | 50 | 50 | 1 |
| 0.6 through 0.8 | 20 | 20 | 1 |
| Above 0.8 | 20 | 20 | 2 |

The ordinary two-sided t probabilities agree for all 90 pairs. All four SIMEX rows lack an instrument count. Applying the ordinary count from the same ordered pair fails to recover any of the four SIMEX probabilities. Keep the original numbers. Matching a different integer degree of freedom cannot establish which variants were used. Obtain harmonized instruments, retained subsets, seeds and original code before claiming study replication.

## Repeat the controls

[Validation results and source hashes](egger-simex/checks.json) include the [TwoSampleMR 0.7.16 Isq definition](https://raw.githubusercontent.com/MRCIEU/TwoSampleMR/v0.7.16/R/rucker.R), [simex 1.8 source](https://cran.r-project.org/src/contrib/simex_1.8.tar.gz) and [mrbayes 0.5.3 dodata](https://raw.githubusercontent.com/cran/mrbayes/0.5.3/data/dodata.rda). Supply verified local copies and an R environment with simex 1.8. If unavailable, skip the corresponding comparison and keep its status unverified. The public lipid example uses 73 variants with `ldlcp2 < 1e-8` and checks the baseline against [mrrobust](https://remlapmot.github.io/mrrobust/examples/mrrobust-examples/). This is independent of P125. The supplied scripts need Python 3, R and a packaged JAR.

```sh
mkdir controls
Rscript --vanilla tools/literature/egger_simex/reference.R rucker.R dodata.rda controls
python tools/literature/egger_simex/check.py --jar omicsmatic.jar --controls controls --out comparison
python tools/literature/egger_simex/audit_p125.py --workbook 41588_2025_2396_MOESM4_ESM.xlsx --rscript Rscript --out audit.json
```

The scripts compare simulation paths, including cross-covariance, both diagnostics, selected estimates and inference. They also exercise suppressed, ordinary, unstable and missing-input paths. The comparison tolerance is 2 × 10⁻¹⁰ relative or 2 × 10⁻¹² absolute. The public example uses 1,000 simulations per level with seed 731. No historical seed or variant panel is inferred from the paper.
