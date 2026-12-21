# Quantile-specific polygenic score effects

Use `score-trend r050` for the quantitative phenotype analysis described by [Mefford et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256909/), `fit` for other covariates, or `gls` for an existing vector of slopes with a joint sampling covariance. All three commands run in Java. The R packages are needed only to repeat the independent software comparison.

**Check the scaling choice.** The [article](https://doi.org/10.1016/j.ajhg.2025.04.013) and [Joel Mefford’s archived code](https://zenodo.org/records/14187837) treat OLS and ratio uncertainty differently when the resample is smaller than the cohort. Compare both settings before interpreting a change in predictive value. The results here do not reconstruct the UK Biobank participant analysis.

## Run the analysis

Use a tab-separated file with one row per observation. `pheno` is a quantitative outcome and `pgs` is the score. The R050 adjustment also requires numeric `age`, `sex` and `PC1` through `PC10`. Use consistent sex coding. The program adds age squared and the age by sex interaction. For `fit`, list the desired numeric predictors in `--covariates` or omit that option for an intercept alone.

Use a new output directory for each run. These examples use the synthetic `input.tsv` and `draws.tsv` generated under `comparison/oracle` below. Replace `omicsmatic.jar` with the executable JAR.

```sh
java -jar omicsmatic.jar score-trend r050 --input input.tsv --out full --no-config --no-log
java -jar omicsmatic.jar score-trend r050 --input input.tsv --draws draws.tsv --scaling paper --out paper --no-config --no-log
java -jar omicsmatic.jar score-trend r050 --input input.tsv --draws draws.tsv --scaling zenodo --out archive --no-config --no-log
java -jar omicsmatic.jar score-trend fit --input input.tsv --covariates age,sex --replicates 120 --m 256 --seed 73 --lambda 1.2 --out custom --no-config --no-log
java -jar omicsmatic.jar score-trend gls --input paper/effects.tsv --covariance paper/covariance.tsv --out replay --no-config --no-log
```

1. Rows with blank or `NA` phenotype or score are omitted before indexing. Resolve missing covariates in retained rows before fitting. The two linear regressions use the same rows, with an intercept. Each residual vector is centered and divided by its sample standard deviation.
2. Fit OLS and 19 quantile regressions with an intercept at τ = 0.05, 0.10, …, 0.95. Java profiles out the intercept using a residual order statistic. It brackets the slope using supporting lines of the quantile loss. If that search is inconclusive it calls [QuantileRegression.fitExact](../../src/main/java/org/jlinalg/regression/QuantileRegression.java). Tied optima can lead different solvers to choose different slopes.
3. Draw the same m rows with replacement for all 20 slopes in a replicate. The standardized residuals stay fixed. The default is 1,000 replicates with m = min(n, 10,000) and seed 1. Use `--replicates`, `--m` and `--seed` to change them. The study describes a cap on m. Java retains the full estimation sample, corresponding to `trim=FALSE` in the archived function.
4. For exact cross-software replay supply `--draws`, a headerless TSV with one row per replicate and m one-based indices into the retained rows. Omit `--seed`. Java uses SplittableRandom and a matching integer seed alone will give different draws in R. The software requires at least 20 replicates for a 19-dimensional covariance. Use enough replicates to check numerical and interval stability.

## Interpret the output

| File | Contents |
| --- | --- |
| `effects.tsv` | OLS and quantile slopes, bootstrap SEs, squared slopes, QR/OLS ratios, ratio SEs and 95% interval endpoints |
| `covariance.tsv` | 20 × 20 joint sampling covariance of OLS and QR slopes |
| `ratio-covariance.tsv` | 19 × 19 joint sampling covariance of ratios |
| `bands.tsv` | Per-quantile decisions for each λ, defaulting to 1.05, 1.1, 1.2, 1.5 and 2 |
| `trends.tsv` | Linear and quadratic coefficients, SEs, two-sided normal p-values, full ML log likelihood, residual Q and omnibus moderator tests |
| `comparison.tsv` | Likelihood ratio and upper-tail χ² p-value for adding the quadratic term, with one degree of freedom |

The OLS slope equals the residual correlation. The QR squared slopes follow the article’s convention and need not behave like a fraction of variance explained. A ratio is unreliable when OLS is near zero. Check the sign and magnitude of OLS, changes of sign across replicates and opposite-signed quantile effects. The paper assumes positive, significant OLS associations. Java preserves negative slopes and warns.

### Two scaling conventions

- `paper` (default) multiplies both the sample covariance of the slope vectors and the sample covariance of their ratios by m/n. To construct percentile intervals with this covariance, the implementation shrinks each ratio’s deviations from its bootstrap mean by √(m/n). The article does not prescribe that last construction.
- `zenodo` follows the archived `qr.boot` and `plot.boots`. Shrink each QR slope around its own bootstrap mean by √(m/n), keep each OLS replicate unchanged, then divide. Both conventions agree at m = n. They also give the same QR covariance for the trend tests up to rounding.

For B replicates, take ordered ratios at one-based positions ceil(0.025 B) and floor(0.975 B), following `plot.boots`. The separate extreme-value helper `qr.maxmin` uses a ceiling at the upper end. The decision is `above` if the lower endpoint exceeds λ and `below` if the upper endpoint falls below 1/λ. The article calls this a nominal 0.10 non-equivalence test. An `overlap` result does not establish equivalence. No multiplicity adjustment is applied.

### Trend tests

Use the QR block of the slope covariance. An independent-effect meta-analysis would discard the shared sampling variation. The [Java implementation](../../src/main/java/org/jlinalg/cli/ScoreTrend.java) whitens the slopes and the design by Cholesky factorization and fits the nested models with QR decomposition. Both models include an intercept. The quadratic omnibus test concerns both moderators. The likelihood ratio compares the two models with fixed sampling covariance and tests only the added quadratic term.

For `gls` supply a table with `tau` and `slope`, and a symmetric positive definite covariance table beginning with a `tau` column. Use at least three strictly increasing quantiles between 0 and 1. Column labels and row labels must match the literal quantile labels in the effect table in order. An optional leading `OLS` row must appear in both tables and is excluded from the trend fit. Only `trends.tsv` and `comparison.tsv` are written by this command.

**SKIP3** means a required file is absent. Restore the path shown in `WARNINGS.md`. **FAIL2** means the data, options or fit failed. Check the adjustment rank, score variation, row indices and covariance labels. A singular bootstrap covariance can arise from repeated draws or tied effects. Inspect the data and increase independent replicates where appropriate. Retry in a new directory. Failed batches publish no partial tables.

## Validation and study limits

The [public-table audit](../../tools/literature/scoretrend/study.py) joins all 25 trait names and codes in Tables 1 and 2. At λ = 1.2 the printed counts give 115 flagged quantiles, 18 traits with at least two and four with none. The results text gives 15 traits with at least two. EBMDT lists 3,569 observations despite the stated minimum of 9,000. EGCR and EGCY have negative OLS slopes. The table audit preserves thresholded p-values and treats a printed 0.001 as equal to the cutoff.

The archive’s `doTrendTest` indexes a coefficient named `prs`, while `cqr` fits `pgs`. The [R comparison](../../tools/literature/scoretrend/oracle.R) verifies that this call fails, then passes the fitted `pgs` slopes to the original `mr` function. Its coefficient and omnibus results agree with explicit [metafor multivariate regression](https://wviechtb.github.io/metafor/reference/rma.mv.html). The archive helper does not return a likelihood ratio. The comparison obtains it independently from two ML fits using `anova`.

To reproduce the software checks, install [quantreg 5.95](https://cran.r-project.org/src/contrib/Archive/quantreg/quantreg_5.95.tar.gz) and [metafor 4.2-0](https://cran.r-project.org/src/contrib/Archive/metafor/metafor_4.2-0.tar.gz) with their dependencies. Use Python 3, Java 21 and Rscript. Save [PMC12256909.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256909.1/PMC12256909.1.xml) and [qcr.analysis.ajhg.r](https://zenodo.org/records/14187837/files/qcr.analysis.ajhg.r) under `refs`. The [verifier](../../tools/literature/scoretrend/compare.py) checks their hashes before use. Run from the project root.

```sh
python -B tools/literature/scoretrend/compare.py --jar omicsmatic.jar --refs refs --out comparison
```

Read `comparison/published.tsv` for printed study values and `comparison/comparison.json` for agreement on synthetic data. With 512 synthetic observations and 120 resamples of 256 rows, the two implementations agreed on the covariance matrices, trends, intervals and all 95 band decisions per mode. At λ = 1.2 the paper convention flagged nine quantiles and the archived convention flagged seven. These numbers illustrate a software choice. The UK Biobank observations, original draws and full study covariance matrices were unavailable.

The local check used R 4.6.1 with the archived Windows quantreg 5.95 binary for R 4.3 and metafor 4.2-0 built from source. SparseM and metadat reported that they were built for R 4.6.2. The verifier checks the loaded statistical package versions before comparing results.
