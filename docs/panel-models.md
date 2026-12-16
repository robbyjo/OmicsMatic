# Regression, balancing and forest plots

Use the [glmnet](literature/panel-models/GLMNET.md), [logistf](literature/panel-models/LOGISTF.md) and [GenomeStudio export](literature/panel-models/GENOMESTUDIO.md) guides to match a paper to its inputs, software version and tested operations. GenomeStudio support begins with exported calls. Intensity clustering requires the proprietary software.

**SKIP3 means the analysis was skipped.** Restore the named input or install the indicated dependency in an authorized environment. If you lack access, leave that analysis skipped. **FAIL2 means the analysis failed.** Check the reported row, scale, model and convergence. Use a new output directory when retrying. Check `WARNINGS.md` even when the exit code is zero.

## Match one cohort to another

[R039](https://doi.org/10.1038/s41586-025-09542-6) reweighted ALSPAC to match MCS on sex, maternal age and maternal education. Each row needs a distinct ID, binary target (1 for the reference cohort and 0 for a control) and complete numeric covariates. Encode categorical factors with one indicator per nonreference level. Include powers explicitly to balance additional moments.

```text
java -jar omicsmatic.jar study-stats balance --input cohort.tsv --id id --target reference --values sex,age,education --out matched
```

The Java solver minimizes the log partition function using damped Newton steps. It uses uniform base weights and constrains the weighted control means to match the target means. Reference weights stay at one and controls sum to the reference count, following [ebal 0.1-8](https://github.com/cran/ebal/tree/2965641abcfc9ba2d2aa4115a04cb557613ac660). Inspect `balance.tsv`, individual weights in `results.tsv` and control effective sample size in the manifest. A small effective size can indicate weak overlap. Remove linearly dependent indicators or investigate failed overlap before interpreting results. Matching these moments does not establish comparability on unmeasured variables.

## Rank correlated predictors

R039 also estimated predictor importance from correlations extracted from a fitted model. Supply a full, positive definite correlation matrix with one row-label column and identical variable order on both axes. The first variable is the outcome. There must be 2 to 16 predictors.

```text
java -jar omicsmatic.jar study-stats dominance --input correlations.tsv --out importance
```

The analysis solves every subset once. It averages increases in R² first over subsets of equal size, then equally over sizes. See `conditional.tsv` for size-specific averages and `results.tsv` for contributions, percentages and ranks. A zero full-model R² makes percentages undefined. The original [misty 0.6.8 routine](https://github.com/cran/misty/blob/eb8408bc0acb493b39ae9baca2cebd6426f6cc3d/R/dominance.manual.R) provides the numerical control. The checks use seeded data. They do not reproduce the individual cohort fits, structural equation model or study-specific weights.

## Plot one aligned contrast

Supply TSV columns `group`, `effect` and `se`. Check effect allele, direction and units first. For odds ratios supply the log odds ratio and its standard error on the log scale. The plot retains the input scale and row order. Square area is proportional to inverse variance. The table reports two-sided 95% normal limits.

```text
java -jar omicsmatic.jar study-stats forest --input estimates.tsv --out plot
java -jar omicsmatic.jar study-stats forest --input independent.tsv --pool fixed --out pooled
```

[R033](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/) used meta to plot ancestry estimates. The default only draws groups. The [study extraction script](../tools/literature/panel_models/forest_study.py) reads Supplementary Table 15 for the four examples in Extended Data Fig. 6. Missing estimates are never filled in. Check `forest.svg` against `results.tsv`.

P128 combined ADSP and FHS results using a fixed-effect model. Use `--pool fixed` only for independent estimates of a common effect. The calculation uses [inverse variance weighting](https://rdrr.io/cran/meta/man/metagen.html). It does not infer sample overlap, run random-effects analyses or reconstruct METAL. The independent pooling control uses two synthetic cohorts.

## Recheck the packaged commands

The [numerical checker](../tools/literature/panel_models/panel_check.py) requires Python 3.10 or later, Java and R. Save the four original R files in [methods.json](../tools/literature/panel_models/methods.json) under the listed filenames in a local directory. The checker verifies all four SHA-256 digests before running the [R controls](../tools/literature/panel_models/check_panel.R). Use new output directories.

```text
python tools/literature/panel_models/forest_study.py --out study
python tools/literature/panel_models/panel_check.py --jar omicsmatic.jar --sources sources --study study --out comparisons
```

Across five seeded cohorts, all 1,170 row weights agreed with ebal to within 3 × 10⁻¹². Five correlation matrices gave 20 predictor contributions within 10⁻¹⁴ of misty, with identical ranks. The two-cohort control checked fixed-effect pooling and normal limits against R. All 24 ancestry estimates and standard errors matched the [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx). Both tested packages produced identical result tables and SVG files for these inputs.
