# Quantitative trait models

| Study task | Command and evidence |
| --- | --- |
| Rank-normalize traits, fit an additive pedigree model or recover original R residuals | [GenABEL](literature/trait-models/GENABEL.md) |
| Compute linkage disequilibrium and draw a map | [Haploview](literature/trait-models/HAPLOVIEW.md) |
| Evaluate enrichment and interpret annotation clusters | [DAVID](literature/trait-models/DAVID.md) |
| Estimate observed-scale variance from frequency and LD groups | `study-stats greml-ldms` for Java REML or `study-stats mph-original` for [MPH](https://jiang18.github.io/mph/) |
| Estimate variance by one zero-start MINQUE step | `study-stats he` |

**SKIP3 means no result.** Restore the named input or install the requested runtime on a permitted system. **FAIL2 means the analysis failed.** Check the model, inputs and diagnostics. Retry in a fresh output directory. Read `WARNINGS.md` even for successful runs.

**Check fitted heritability.** On the public skin benchmark the Java profile likelihood reached the upper bound in 16 of 16 fully adjusted fits. The original GenABEL optimizer did so in four. Use the original runtime to reproduce its optimizer and residuals.

## Heritability from multiple relationship matrices

The [R038 study](https://doi.org/10.1038/s41586-025-09720-6) used eight frequency and LD partitions. The Methods describe initialization with genetic variances zero and residual variance one, followed by a single MINQUE iteration. Java `he` uses this initialization with orthogonal contrasts to remove the intercept and specified fixed effects. The [MPH paper](https://doi.org/10.1093/bioinformatics/btae298) explains the link to Haseman–Elston regression.

The [R022 study](https://doi.org/10.1038/s41586-024-08217-y) used two LD bins in each of three frequency groups and adjusted for sex and ten principal components. Use separate fits for separate cohorts. These commands accept prepared matrices. They do not compute LD bins, generate covariates, transform case-control estimates to the liability scale, or pool cohorts.

### Files and native commands

Use tab-separated files. Include one unique `id`, a numeric phenotype and optional numeric covariates per individual. Encode factors with a nonredundant indicator set. An intercept is included. Supply complete observations from one cohort and align identifiers exactly.

```text
id	trait	age
p0000	1.3	52
p0001	0.6	47
```

In the second file list a unique name and the prefix of each MPH matrix. These examples show the first two rows. Supply all strata for your model.

```text
name	prefix
rare_low_ld	grms/rare_low
rare_high_ld	grms/rare_high
```

Each prefix is relative to the list unless absolute. It selects `.grm.iid` and `.grm.bin`. Supply one ID per line. The [MPH binary format](https://github.com/jiang18/mph/blob/7e984eb06d6a55f378769a7d600c2ea24b4634e8/src/grm.cpp#L59-L70) starts with a little-endian 32-bit dimension and a positive single-precision weight. The remaining floats are the lower triangle in column order including the diagonal. Java divides stored sums by the weight. Renaming files from other tools or supplying normalized values with a marker-count weight gives incorrect inputs. Check disjoint marker membership first. Matrices alone cannot prove disjointness.

```sh
java -jar omicsmatic.jar study-stats he --input traits.tsv --outcome trait --adjust age --grms grms.tsv --out he
java -jar omicsmatic.jar study-stats greml-ldms --input traits.tsv --outcome trait --adjust age --grms grms.tsv --out reml
```

Java matches individuals by ID and checks the matrices. Dense memory use grows with the number of strata times the square of sample count. For biobank-scale REML use the original program with appropriate computing capacity. Java uses exact traces and unconstrained Fisher scoring with step reduction to preserve a positive definite residual-contrast covariance. A rank-deficient system or failed convergence stops the run.

`results.tsv` reports each variance and fraction of the total, the residual `err` and the combined genetic contribution. Java uses inverse expected information for REML and a Gaussian plug-in covariance for the one-step quadratic forms. The delta method accounts for covariance between components. If the one-step fit gives an indefinite covariance, estimates remain signed and uncertainty is unavailable. Java writes `covariance.tsv` only when estimable.

### Original releases

R038 identifies [0.53.2](https://github.com/jiang18/mph/releases/tag/v0.53.2) in Results and [0.54.0](https://github.com/jiang18/mph/releases/tag/v0.54.0) in Code availability. Download and extract the desired official x86-64 Linux release where permitted. Supply the executable itself. The adapter checks its SHA-256 and version. Use simple ASCII IDs and prefixes without spaces or commas. **Keep the results private** because MPH writes individual residuals and local paths.

```sh
java -jar omicsmatic.jar study-stats mph-original --binary /path/to/mph --release 0.54.0 --input traits.tsv --outcome trait --adjust age --grms grms.tsv --out upstream
```

**Both official binaries returned exit code 0 for an invalid zero starting value, printed an error and produced no variance table.** The [v0.54.0 parser](https://github.com/jiang18/mph/blob/7e984eb06d6a55f378769a7d600c2ea24b4634e8/src/option.cpp#L327-L328) requires a positive value. The adapter validates the range, diagnostics, convergence, table structure and component order. Use `he` for the stated zero-start calculation. Using a tiny positive value changes the initialization. The original randomized traces and native exact traces can also give different estimates.

### Reproduce the comparisons

Use Python 3.10+ with Java 17+ and base R. The [verifier](../tools/literature/trait_models/mph_check.py) builds deterministic test inputs and compares Java with a [full-space R implementation](../tools/literature/trait_models/mph_reference.R). On Linux pass both official executables to compare direct and wrapped runs.

```sh
python tools/literature/trait_models/mph_check.py --jar omicsmatic.jar --out native-check
python tools/literature/trait_models/mph_check.py --jar omicsmatic.jar --binary /path/to/mph-0.53.2 --binary /path/to/mph-0.54.0 --out upstream-check
```

The two-, six- and eight-stratum tests compared 88 values per method with R, including component variances, fractions and standard errors. Across all 176 values the largest absolute difference was below 6.875 × 10⁻⁸. For each MPH release, all 12 reported values matched direct execution. These controls test the estimators on synthetic data. Participant genotypes, covariates and phenotypes from DDD, GEL and UK Biobank were unavailable for the original cohort fits.
