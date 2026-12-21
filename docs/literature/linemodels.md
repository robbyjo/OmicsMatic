# Comparing bivariate effects with LineModels

`linemodels` fits probabilistic line models to pairs of estimates with known standard errors. Use it to classify paired effects or compare the three X-inactivation (XCI) scenarios studied by [Fu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) The Java command implements the two-dimensional, fixed-direction model and scale optimization from [Pirinen’s linemodels 0.4.0](https://github.com/mjpirinen/linemodels/tree/f0da5ae07e85ced0be72e0a116ab63471defb384). The study did not specify a version. We used this publication-era release for independent comparisons. The Java command runs without R.

**Use `PROBABILITY` for the published analysis.** This column evaluates the fitted scales with the prespecified priors. `FITTED_PROBABILITY` instead applies the proportions learned during optimization. A trait assignment describes a relationship between two aggregate estimates. It cannot identify individual genes that escape XCI.

## Classify paired observations

Use tab-separated files with headers, optionally gzip-compressed. Replace `omicsmatic.jar` with the executable and use a new directory on each run.

```sh
java -jar omicsmatic.jar linemodels fit --input estimates.tsv --models models.tsv --scales two-stage --error-correlation 0.15 --out paired --no-config --no-log
```

* In `estimates.tsv` use a unique `TRAIT`, a pair of estimates `X` and `Y`, and their positive standard errors `X_SE` and `Y_SE`. Slopes specify the expected Y relative to X. `--error-correlation` describes measurement errors, defaults to zero and must lie strictly between −1 and 1.
* In `models.tsv` give at least two uniquely named rows with `MODEL`, `SCALE`, `SLOPE`, `COR`, `PRIOR`. Use positive scales for optimization. A zero scale is allowed for a fixed null model. Use `Inf` for a vertical line. COR lies in [0,1] and describes concentration around the line in the rotated prior. Larger values concentrate more mass along the line. Prior weights must be nonnegative with a positive finite sum. They are normalized before fitting.
* `--scales fixed` uses the supplied values and is the default. `shared` fits one scale for all models. `separate` fits one per model. `two-stage` first fits a common scale, then uses the resulting scales and mixture proportions to start the separate fit. These modes hold slopes and prior correlations fixed throughout.

The prior covariance has axes along and perpendicular to the specified direction, with variances proportional to 1 + COR and 1 − COR. The largest marginal standard deviation equals SCALE. For each row the program adds its sampling covariance, evaluates the centered bivariate normal density by Cholesky factorization and normalizes in log space. In the EM updates, mean membership probabilities supply the mixture weights. The scale step minimizes the negative conditional expected log likelihood on log scales using Brent for a shared scale and BFGS for separate scales. Non-improving updates are rejected. The upstream stopping rule uses unchanged parameters or a log-likelihood gain below 0.001. This command covers the bivariate operations above. Higher-dimensional fitting, slope optimization, feature regression, simulation and Gibbs sampling are outside this implementation.

| Output | What to inspect |
| --- | --- |
| `parameters.tsv` | Initial and fitted scales, slopes, prior correlations, mixture weights and training log likelihood for each stage |
| `diagnostics.tsv` | Training and scoring counts, measurement correlation, iteration counts and stopping reason |
| `posterior.tsv` | Each observation and model with specified prior, reporting probability and fitted-weight probability |
| `classification.tsv` | Highest reporting probability and its model. A group requires probability **strictly greater than 0.80**. Other rows remain `uncategorized`. At a tie the first model is listed in BEST. |

**Inspect `WARNINGS.md` and `analysis-status.json`.** For `SKIP3`, restore missing files or supply enough training observations. For `FAIL2`, check the input columns, units, model parameters and standard errors. If the fit hit `--max-iterations` (default 10000), investigate model identifiability before raising it. Failed and skipped fits produce no partial analysis tables. Review optimizer warnings before interpreting any completed fit.

## Reproduce the R051 comparison

The [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) state 34 traits. [Table S9, supplement pages 46–47](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc1.pdf) gives **35 UK Biobank traits and three FinnGen entries per region**. Those entries agree with the sex-specific X heritability screen in [Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc2.xlsx) at FDR < 0.05 in both sexes. Height, BMI and weight occur in both cohorts. Keep their cohort identifiers separate. No specific 34-trait list can be verified.

Use the repository root and Python 3.11+ with pypdf (tested with 6.21.4). Place [PMC12256796.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml), `mmc1.pdf` and `mmc2.xlsx` from the links above in `refs`. The [study extractor](../../tools/literature/linemodels/study.py) verifies the three hashes and cross-checks the workbook against the PDF. It uses [the GENESIS table reader](../../tools/literature/genesism2/study.py).

```sh
python -B tools/literature/linemodels/study.py --refs refs --out study
java -jar omicsmatic.jar linemodels r051 --input study/h2.tsv --training all --out reported --no-config --no-log
java -jar omicsmatic.jar linemodels r051 --input study/h2.tsv --training ukb --out ukb --no-config --no-log
java -jar omicsmatic.jar linemodels r051 --input study/h2-product.tsv --training all --out product --no-config --no-log
java -jar omicsmatic.jar linemodels r051 --input study/h2-product.tsv --training ukb --out ukb-product --no-config --no-log
python -B tools/literature/linemodels/sensitivity.py --study study --jar omicsmatic.jar --out omissions
```

The `r051` input needs `TRAIT FEMALE FEMALE_SE MALE MALE_SE REGION` as separate columns. Supply fractions, including for standard errors, and the same TRAIT IDs for X and autosome. Female h² is the horizontal coordinate. For each region the initial scale is the larger sex-specific sample standard deviation. The F-XCI, E-XCI and N-XCI slopes are 2, 1.75 and 0.5 on X, and 1, 0.875 and 0.25 on autosomes. Both fits use prior correlation 0.999, independent measurement errors and equal reporting priors.

`--training all` fits and scores every input row. `--training ukb` excludes IDs starting with `FinnGen:` from scale and weight estimation but scores them alongside the training rows. The product sensitivity replaces the rounded UKB h² with M × π × σ² from Tables S4 and S5. It retains Table S3 standard errors and FinnGen estimates.

| Input and training set | Table S9 groups matched | Probabilities matching to four decimal places |
| --- | ---: | ---: |
| S3, all entries | 76/76 | 90/228 |
| S3, UKB only | 76/76 | 60/228 |
| UKB product, all entries | 76/76 | 63/228 |
| UKB product, UKB only | 76/76 | 61/228 |

The largest absolute difference using S3 and all entries was 0.005362 for CYSC on X. The group comparisons count uncategorized entries. On X, 34 of 38 were uncategorized, two grouped with E-XCI and two with N-XCI. On autosomes 17 were uncategorized, 15 grouped with F-XCI and six with E-XCI. The published inputs have finite precision. The original training set and unrounded estimates are unknown.

[The omission analysis](../../tools/literature/linemodels/sensitivity.py) fits every subset of 34 out of 35 UKB traits, scoring the 34 retained traits and three FinnGen rows per region. Three of 2,590 classifications changed from Table S9. All three involved FinnGen height. Omitting UKB height changed its X classification from E-XCI to uncategorized. Omitting DBP or hBMD changed its autosomal classification from uncategorized to F-XCI (probabilities 0.8218 and 0.8021). These checks measure sensitivity to selection. They cannot determine the authors’ training set.

## Independent software check

Install [linemodels 0.4.0](https://github.com/mjpirinen/linemodels/tree/f0da5ae07e85ced0be72e0a116ab63471defb384) in an accessible R library for this step. If installation is unavailable, skip the R comparison. The [reference script](../../tools/literature/linemodels/oracle.R) uses the original functions. The [comparator](../../tools/literature/linemodels/compare.py) checks ordered model and trait identifiers, training parameters, both posterior sets, and strict classifications. Its success status concerns software agreement. Use `discrepancy.tsv` for the independent publication comparison.

```sh
Rscript --vanilla tools/literature/linemodels/oracle.R study/h2.tsv oracle all
python -B tools/literature/linemodels/compare.py --java reported --oracle oracle --study study --out comparison --atol 1e-7 --rtol 1e-7
Rscript --vanilla tools/literature/linemodels/oracle.R --example original
java -jar omicsmatic.jar linemodels fit --input original/example.tsv --models original/models.tsv --scales two-stage --error-correlation 0.15 --out example --no-config --no-log
python -B tools/literature/linemodels/compare.py --java example --oracle original --out example-check --atol 1e-7 --rtol 1e-7
```

For the other fits, use the matching input file and training option in both programs. For instance, compare `omissions/01/fit` to the R run on `omissions/01/h2.tsv` with `ukb`. Omit `--study` on reduced inputs. The example uses the first two dimensions of the package’s 100-row example with unequal priors, a negative slope and correlated estimation errors.
