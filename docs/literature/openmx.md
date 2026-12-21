# Fit univariate twin models with Java or OpenMx

Use `openmx ace` to estimate additive genetic (A), shared environmental (C) and individual environmental (E) variance. Use `openmx r049` for the fatty-acid analyses described by [Yan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/) in AJHG. Both commands fit one outcome at a time with the same intercept and regression slopes across twins and zygosity groups.

**Before interpreting results** check the pair counts, missing values, transformation, boundary flags and `WARNINGS.md`. The paper does not report its exact OpenMx version, rank convention or mean specification. Fitting the authors’ estimates again requires access to the [TwinsUK records](https://twinsuk.ac.uk/researchers/access-data-and-samples/request-access/). The validation below uses public software examples and synthetic controls.

## Inputs

Use a tab-separated table with one row per twin. The identifier `pair` must be unique across families, `twin` must be 1 or 2 and `zygosity` must be MZ or DZ for both members. Use finite numeric traits and covariates. Leave missing measurements blank or use `NA`. Include complete pairs from both groups. Supply enough independent observations to estimate all coefficients and residual variation.

A second optional TSV defines traits from original columns. For example, save this as `traits.tsv`.

```tsv
trait	operation	inputs
total	sum	x,y
ratio	ratio	x,y
```

The ratio is x divided by y. A missing input yields a missing trait. Check that every observed denominator is positive. To model SFA, MUFA or PUFA, specify the measured constituents for each sum. Use a consistent scale for all constituents. A derived trait cannot reference another derived trait.

## Commands

Use a new directory for each run. These examples use the filenames created by the comparison below. Replace `omicsmatic.jar` with your executable JAR. The first command also works with just the JAR and your own twin table. The last command requires `Rscript` with OpenMx on the library path.

```sh
java -jar omicsmatic.jar openmx ace --input twins.tsv --traits bmi --missing fiml --models ACE,AE,CE,E --out bmi-models --no-config --no-log
java -jar omicsmatic.jar openmx ace --input adipose.tsv --traits x --covariates age,BMI --transform rank --offset 0.5 --out adjusted --no-config --no-log
java -jar omicsmatic.jar openmx r049 --input adipose.tsv --tissue adipose --traits x,total,ratio --derived traits.tsv --out adipose-fits --no-config --no-log
java -jar omicsmatic.jar openmx r049 --input serum.tsv --tissue serum --traits x,total,ratio --derived traits.tsv --out serum-fits --no-config --no-log
java -jar omicsmatic.jar openmx ace --input twins.tsv --traits bmi --missing fiml --engine openmx --out bmi-openmx --no-config --no-log
```

The default `ace` fit uses Java, ACE, raw values, an intercept and complete pairs. With `--missing fiml`, a twin with an observed outcome and all selected covariates contributes a marginal Gaussian likelihood if the other twin is unavailable. A missing covariate excludes that twin’s outcome. No values are imputed. Each adjustment selects its own sample. Compare models only on the same observations and scale.

For `--transform rank`, the outcome transformation is Φ⁻¹((rank − offset)/(n + 1 − 2 × offset)). The default offset is 0.5. Values in [0, 1) are accepted. Use average ranks for ties across all observed values of each trait, including singletons, before any covariate or pair exclusions. Subset the input first if your ranking population differs. The transform follows any sums or ratios. Covariates remain on their input scale.

## R049 models

Both tissues use ACE, rank transformation and complete pairs. Use `--transform raw` only for already normalized outcomes in this mode. For a different adjustment or population choose `ace`. The reported numbers below are checks, never sampling targets.

| Tissue | Reported complete pairs | Adjustment | Required covariates |
| --- | --- | --- | --- |
| Adipose | 105 MZ and 138 DZ | age | age |
| Adipose | same cohort | age_cell_types | age, adipocyte, macrophage, MVEC |
| Adipose | same cohort | age_bmi | age, BMI |
| Adipose | same cohort | age_bmi_cell_types | age, BMI, adipocyte, macrophage, MVEC |
| Serum | 88 MZ and 107 DZ | age | age |

The [table audit](../../tools/literature/openmx/study.py) extracts 159 printed heritabilities with row and cell provenance. Table 1 contains 21 adipose and 15 serum estimates. Table 2 gives 15 of 41 ratios selected using age-adjusted h² ≥ 0.15. [Tables S3 and S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx) give 63 and 45 sensitivity estimates. Leave the 26 unreported ratios unspecified. The CLI reports all requested fits, including ratios below the selection threshold.

**Reporting discrepancy.** Seven age-adjusted adipose acids fall below the abstract’s 5% minimum, including six printed zeros. For C18:1trans, h² changes from 0.43 to 0.13 with the cell covariates and to 0.38 with BMI alone. Differences between rounded estimates do not establish significance.

## Model and outputs

The within-twin variance is V = A + C + E. The covariance is A + C for MZ pairs and A/2 + C for DZ pairs. AE fixes C at zero, CE fixes A at zero and E fixes both. Java uses orthogonal sums and differences, QR factors for each variance stratum, and a profile likelihood search that includes boundaries. The optional R adapter fits the two raw-data groups with shared parameter labels and definition variables. It centers and scales internally and restores the original coefficients, variances and likelihood. Each fit starts one R process. Use `--rscript PATH` for a specific executable and `--timeout SECONDS` to change the per-fit limit of 300 seconds.

- `estimates.tsv` reports retained and complete pairs by zygosity, singletons, omitted pairs, the ranking population (zero if raw), variance components, fractions h² = A/V, c² = C/V and e² = E/V, fitted correlations, −2 log likelihood with Gaussian constants, and AIC with the nominal free parameter count.
- `coefficients.tsv` gives the common intercept and slopes. The model is univariate and does not estimate cross-trait covariance.
- `boundary` lists free components below 10⁻⁷ of V. A dash means none. Review near-zero estimates before inference. The command does not calculate confidence intervals or likelihood-ratio p-values.
- **SKIP3** means an input or runtime is missing. Restore the named file or install [OpenMx](https://cran.r-project.org/package=OpenMx) in the library used by Rscript. Select Java explicitly to run without R. **FAIL2** means the request, data or fit failed. Check the diagnostics, paired observations, design rank and convergence. Retry in a fresh directory. A failed batch publishes no partial fit tables.

## Reproduce the comparison

Place these four files under `refs`. The [comparison script](../../tools/literature/openmx/compare.py) verifies hashes before running the two packaged copies of the [OpenMx demo](https://github.com/OpenMx/OpenMx/blob/master/demo/UnivariateTwinAnalysis_MatrixRaw.R).

- [OpenMx 2.22.10](https://cran.r-project.org/src/contrib/Archive/OpenMx/OpenMx_2.22.10.tar.gz) and [OpenMx 2.23.3](https://cran.r-project.org/src/contrib/OpenMx_2.23.3.tar.gz). Check the [archive](https://cran.r-project.org/src/contrib/Archive/OpenMx/) if a release has moved.
- [PMC13087407.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/PMC13087407.1.xml) and [mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx).

Run from the project root with Java 21, Python 3, R, OpenMx 2.23.3 and testthat. Both demos run with the same installed runtime. The Windows check used R 4.6.1 with binaries built for 4.6.2, which produced a patch-version warning.

```sh
python -B tools/literature/openmx/compare.py --jar omicsmatic.jar --refs refs --out comparison
```

Read `comparison/comparison.json` and `comparison/published.tsv`. To replay the examples use the input tables from `comparison/oracle` and the definition file from `comparison`. The public demo uses 7 × log(BMI) for younger female twins. It retains 862 complete pairs and 53 singletons and omits five pairs. The ACE estimate is h² ≈ 0.78105 with C at the boundary. The comparison checks four public-data models and 15 synthetic tissue fits. For those 15 fits R independently calculates ranks, sums and ratios before the OpenMx call. The data and [generation code](../../tools/literature/openmx/oracle.R) allow checks of covariate ordering and transformation choices without access to private study records.
