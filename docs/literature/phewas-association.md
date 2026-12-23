# Adjusted phenotype-wide association tests

Use `phewas associate` for a panel of disease indicators or quantitative traits. Each model has an intercept, one numeric predictor and the specified numeric covariates. The software fits a separate model per predictor and phenotype. It uses Java and requires no R installation for analysis.

**Read WARNINGS.md and models.tsv first.** Use only the fitted rows in `associations.tsv`. An exit of 3 (SKIP3) means an input file is unavailable. Restore the file. For exit 2 (FAIL2), check the reported input problem or model failure, correct it and retry in a new directory. Inspect omitted tests even after a successful run. Keep individual records and their paths in private storage.

## Score and genotype analyses

In a tab-separated file, use one row per person, a unique nonmissing `eid` and explicit `NA` for missing numbers. Supply a comma-separated list of columns in each role. Names must be distinct across roles. Prepare covariates before analysis, including transformations and indicator columns for categories. Binary outcomes use 0 for control and 1 for case. A numeric 0/1 column supplied as quantitative is a linear outcome.

```sh
java -jar omicsmatic.jar phewas associate --input score.tsv --predictors x1,x2 --coding score --covariates age,sex,pc --binary disease,other,rare,fixed --quantitative trait --out scores
java -jar omicsmatic.jar phewas associate --input genotype.tsv --predictors x1,x2 --coding genotype --covariates age,sex,pc --binary disease,other,rare,fixed --quantitative trait --out genotypes
```

* Use `--coding score` for numeric exposures such as an already calculated polygenic score. This mode also accepts carrier indicators. Effects are per unit in the supplied scale.
* Use `--coding genotype` for additive 0/1/2 hard calls. Confirm allele orientation upstream. For each complete sample, `allele_freq` is the number of coded alleles divided by twice the number of individuals. **HWE_p is the lower-tail chi-square probability used by [PheWAS 0.99.6](https://github.com/PheWAS/PheWAS/blob/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/phe_as.R#L44-L58).** Use `HWE_upper` for the conventional upper tail. Both fields use all complete participants, including cases. Neither is a control-only exact test.

## Use assigned phenotypes

Pass a [phewas deep table](deepphewas.md) in place of the outcome lists. Group rows by phecode, with exactly one row for every cohort ID in each group. Participant order can differ. The program uses the classification field and omits excluded and below-threshold participants from that outcome. It processes one long-table outcome at a time. A raw [map-codes export](phewas-r/WORKFLOW.md) still needs case, control and exclusion assignments.

```sh
java -jar omicsmatic.jar phewas associate --input score.tsv --predictors x1,x2 --coding score --covariates age,sex,pc --deep score.deep.tsv --out assigned
```

## Model decisions

* Only rows complete for the current outcome, predictor and covariates enter the fit. `n_no_snp` counts missing predictors among people with the outcome recorded, before covariate filtering. `--min-records` defaults to 20 overall and separately for cases and controls. A constant outcome or predictor cannot be tested.
* Logistic models report log odds, standard errors, odds ratios and two-sided Wald probabilities. A pivoted QR solves each weighted step. The final working QR supplies the covariance, following R. Linear models use residual variance and a two-sided t test. Inspect the direction and scaling of each predictor. No relatedness or population adjustment occurs beyond the supplied design.
* The command withholds singular, nonconverged, numerically perfect and boundary fits. It omits logistic fits with an absolute linear predictor above 30 during iteration. Review sparse cells, separation, missingness and redundant columns. No penalized fit is substituted.
* `models.tsv` retains skipped rows with reason codes if at least one model succeeds. `p` and `q` are numeric. The `p.value`, `bonferroni` and `fdr` columns are decisions at `--alpha` (default 0.05). The [original package](https://github.com/PheWAS/PheWAS/blob/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/phewas.R#L85-L118) counts successful tests across all requested pairs. Bonferroni uses alpha divided by that count. Benjamini–Hochberg uses the same set. Splitting the panel changes this family. The command does not implement simpleM, profile intervals, factor expansion or alternative adjustment grids.

## Study evidence

[The DCM study, P090](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/) reports logistic regression of disease outcomes on a polygenic score with age, age squared, sex and ten principal components. Its Figure 6 caption also refers to linear regression. Check the intended model before interpreting the panel. The exact historical software and cohort inputs are unavailable.

[The mucin study, P235](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) reports associations with sex, age and three principal components. Its [supplement, Tables S7–S21](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx) has 21,982 logistic rows. Cases plus controls matched the reported totals throughout. Recomputing two-sided Wald probabilities from the published coefficients and standard errors gave the same 14 rows below the paper’s fixed threshold of 2.7 × 10⁻⁵. Rows may overlap across sheets. Use that fixed threshold separately from the package defaults.

**Precision warning.** Tables S20 and S21 have 1,400 rows outside the joint probability and odds-ratio bounds obtained by assuming all inputs and outputs were rounded to eight decimal places. All negative coefficients on these sheets fit seven decimal places. Allowing seven places for negative coefficients leaves three exceptions, S20 phenotype 561 and S21 phenotypes 585.34 and 145. The original rounding process is unknown. We retained the published values and all discrepancies. This checks aggregate arithmetic only. It cannot recover individual-level model fits.

## Reproduce the checks

Run `python tools/literature/phewas_association/verify.py --jar omicsmatic.jar` with Java 17+, R and dplyr. The verifier checks both original source hashes before execution. Use `--sources DIR` with `phe_as.R` and `phewas.R` for offline comparisons. It generates two 1,200-person panels, compares estimates, standard errors, counts, probabilities and decisions with the original R functions and tests the long-table bridge in reverse ID order. These are synthetic software tests.

Run `python tools/literature/phewas_association/p235.py` to verify the pinned public workbook in memory, or pass `--workbook FILE` for a local copy. See the [comparison results and remaining discrepancies](phewas-association/RESULTS.json). No individual-level study data are included.
