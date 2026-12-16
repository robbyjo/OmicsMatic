# Robust cis-eQTL discovery in four training splits

Use `robust-eqtl` for one gene in one brain region. Supply paired, independently prepared expression residuals and effect-allele dosages. The command fits each eligible SNP in four overlapping training sets and returns fold statistics and an inverse-variance summary.

**Choose the appropriate engine before interpreting results.** The [R015 article](https://doi.org/10.1038/s41588-026-02646-3) names robustbase and sfsmisc. The authors’ [released helper](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/cisEQTL_helper_functions.R) calls MASS and sfsmisc. The two estimators give different results. The command requires an explicit choice.

| Engine | Fit and inference | Interpretation |
| --- | --- | --- |
| `released` | `MASS::rlm` and `sfsmisc::f.robftest` 1.1-20 | Replays the released fit and test on supplied folds. The F test uses the weighted design covariance. Its statistic can differ from the squared coefficient t value. |
| `robustbase` | `robustbase::lmrob` 0.99-4-1 with its coefficient t test | Sensitivity analysis using the package named in the paper. The sfsmisc F test only accepts an `rlm` fit. No equivalent test is implied. |

## Prerequisites and warnings

Use a local Rscript executable with the selected packages available to `Rscript --vanilla`. For a private library, set `R_LIBS_USER` in the calling environment. Verify with `Rscript --vanilla -e 'print(.libPaths())'`. Install only where permitted. Use the [CRAN robustbase archive](https://cran.r-project.org/src/contrib/Archive/robustbase/) with DEoptimR, or the [CRAN sfsmisc archive](https://cran.r-project.org/src/contrib/Archive/sfsmisc/) with MASS. Source packages can require R build tools and compilers. The [validation record](literature/robust-eqtl/README.md) gives the versions and checksums.

- **SKIP3** means the file, executable or selected package version is unavailable. Restore the named prerequisite or skip the analysis if installation is prohibited. No automatic package changes or estimator substitution occur.
- **FAIL2** means the input, fit or output check failed. Inspect `WARNINGS.md` and the terminal diagnostic. Check the genome build, fold sizes, dosage variance, expression values and convergence. Rerun in a new directory. Never interpret a missing result as a null finding.
- **Completed with warnings** is expected. The command records the paper and source discrepancy and the overlap between training samples. Treat pooled P values and SEs as descriptive. They assume independent estimates even though the same samples contribute to multiple splits.

## Input and execution

Prepare two tab-delimited files, optionally gzip-compressed. Keep input and output in authorized storage.

1. Start the sample matrix with columns `id`, `fold`, `expression`, then one column per variant ID. Use unique sample IDs, supplied integer held-out fold IDs from 1 through 4, finite residualized expression and effect-allele dosages from 0 through 2. Supply complete expression data with any adjustment and normalization already performed. Each split trains on the other three folds. Only the dosage and an intercept enter the regression.
2. Supply `variant`, `chromosome`, `position`, `effect_allele`, `other_allele` in the variant annotation table. A single row per matrix variant is required. Positions and the strand-aware transcription start site (TSS) must be positive integers on a common assembly. Use autosomes 1–22. The command filters to the same chromosome within 1,000,000 bp of the TSS, including both endpoints. A variant with any `NA` dosage or no variation in any training split is excluded from the common four-fold analysis.

```sh
java -jar omicsmatic.jar robust-eqtl --engine released \
  --input samples.tsv --variants variants.tsv --gene demo --region DLPFC \
  --chr 1 --tss 1200000 --rscript /usr/bin/Rscript --out released-fit
```

For the sensitivity analysis, change the engine to `robustbase` and choose another output directory. Only this engine accepts `--seed`, default 70892. That seed controls the package's sampling and does not create folds. Keep the same variant order for reproducibility. The R timeout defaults to 3600 seconds and can be set with `--timeout-seconds`.

## Outputs

- `folds.tsv` identifies the held-out fold, training size, beta, coefficient SE and t, named test, statistic and P value. The coefficient summary SE is used for aggregation in both engines.
- `results.tsv` lists every retained variant in input order with alleles, chromosome, position and pooled values. The weight for a fold is 1/SE². The pooled beta is the weighted mean, the pooled SE is the reciprocal square root of total weight, and the two-sided P value uses a normal reference.
- `excluded.tsv` gives the first exclusion reason for each removed variant. `manifest.yaml` records input digests, versions, analysis settings and output hashes. Read `analysis-status.json`, `WARNINGS.md` and `runtime.log` before use.

The scope ends at the unpruned estimates. LD pruning, P-value products, multiple-testing adjustments and expression prediction are separate steps. The command rejects nonconverged or zero-scale fits and withholds partial results. See the [direct comparison and reproducible test panel](literature/robust-eqtl/README.md).
