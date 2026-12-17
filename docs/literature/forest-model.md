# Forest models on prepared numeric tables

Use `forest-model fit` for classification or regression with [randomForest](https://cran.r-project.org/package=randomForest). Choose [caret](https://topepo.github.io/caret/model-training-and-tuning.html) to tune the number of predictors considered at each split. Java prepares the partitions, checks the returned models and votes, and computes held-out scores. `forest-model matches` runs entirely in Java.

## Before using results

* **SKIP3** means the analysis was skipped. Restore the named file or supply `--rscript` with the correct Rscript path. Install the named packages in that installation if permitted. If installation is unavailable, leave the analysis skipped.
* **FAIL2** means validation or computation failed. Read the terminal message and `WARNINGS.md`. Check identifiers, numeric values, outcome variation, class counts in each training set and the tuning grid. Check runtime limits before raising `--timeout` (default 1,800 seconds). Correct the problem and rerun with a new output path.
* Check `analysis-status.json` and `manifest.yaml`. A directory alone does not establish success. A skip or failure publishes no analysis tables. Review warnings even on success, especially tied votes, missing scores, package versions and R messages.

If permitted, install the required packages in R. The default engine needs randomForest and jsonlite. Add caret only for `--engine caret`.

```r
install.packages(c("randomForest","jsonlite","caret"),repos="https://cloud.r-project.org")
```

## Examples

Use Java 17 or later and replace `omicsmatic.jar` with your JAR path. These examples take tab-separated text files.

```sh
java -jar omicsmatic.jar forest-model fit --input reference.tsv --task classification --engine rf --trees 1000 --balanced true --predict external.tsv --positive B --threshold 0.99 --out classes
java -jar omicsmatic.jar forest-model fit --input regression.tsv --task regression --engine caret --validation ordered --folds 10 --mtry 2,3 --inner-folds 3 --inner-repeats 2 --seed 42 --out regression
java -jar omicsmatic.jar forest-model fit --input wide.tsv --task classification --engine caret --validation holdout --train-fraction 0.7 --repeats 30 --features 1000 --positive B --out repeated
java -jar omicsmatic.jar forest-model matches --input counts.tsv --out matches
```

### Input and sampling

Training columns must start with `id`, `response`, followed by one or more uniquely named numeric predictors. Supply at least four rows. Use complete, finite measurements. A classification response has 2–32 levels, at least two examples per level. Regression requires a varying numeric outcome. The optional prediction file starts with `id`, followed by exactly the training predictors in any order. Identifiers must be unique and disjoint across the two files. Local aliases replace identifiers and predictor names inside R. Output tables restore the original names.

A full-data fit is run 0. Provide a prediction table or request outer validation. Only run 0 scores external rows. Runs 1 onward score held-out rows and use the complement for fitting. Every split is fixed before fitting. The Java random streams derive from `--seed` (default 42). Per-fit R seeds are recorded. Do not split dependent samples across training and testing. Grouped or blocked designs require appropriate prepartitioning. Fit supervised preprocessing within each training set.

| Setting | Behavior |
| --- | --- |
| `--validation cv` | Shuffle within each class for classification or across all rows for regression. Hold out each row once per repeat. Use `--folds` (default 10) and `--repeats` (default 1). |
| `--validation ordered` | One set of consecutive, right-closed groups in input order, following the P168 code. Check for confounding by order and missing training classes. |
| `--validation holdout` | Sample training rows without replacement, rounding the requested fraction down within each class or over all rows for regression. A new partition is generated per repeat. |
| `--features` | Randomly select this many columns without replacement for each fit. Default is all columns. |
| `--mtry` | Candidate predictors per tree split. Defaults to the integer square root of the selected width for classification or one third rounded down for regression, with minimum 1. For caret, a comma-separated grid activates inner tuning. |
| `--inner-folds`, `--inner-repeats` | Repeated inner validation within the current training data. Defaults are three folds repeated twice. Select minimum RMSE or maximum accuracy. A single mtry value fits without tuning. |
| `--trees` | Default 500. Direct classification with `--balanced true` draws the smallest training class size from each class with replacement per tree. The ordinary bootstrap is the default. |
| `--positive`, `--threshold` | Score a class against the rest. The optional selection flag requires its vote fraction to be strictly greater than the threshold. This does not change the predicted class or accuracy. |

### Reading outputs

* `models.tsv` records training sizes, seeds, trees, mtry and per-class draw counts. A zero per-class count indicates ordinary sampling. `tuning.tsv` records the inner score for every grid value when tuning is requested. `versions.tsv` records actual runtime versions.
* `predictions.tsv` identifies run, row, observed response when known, prediction and optional threshold flag. `probabilities.tsv` gives class vote fractions. A tie for first place selects the first tied level in training-table order and emits a warning. Votes are uncalibrated. Check class prevalence and the effects of sampling before interpreting scores.
* `importance.tsv` lists the predictors in each fit and the forest's impurity decrease. The measure is Gini decrease for classification and residual sum-of-squares decrease for regression.
* `metrics.tsv` reports each outer test set separately. Regression gives RMSE, MAE and squared Pearson correlation as in caret. Classification gives accuracy and macro recall. Specifying a positive class adds precision, recall, F1 and rank-based AUC with ties receiving half credit. Undefined scores are omitted with a warning. Repeated test sets overlap.
* For `matches`, supply exactly `id`, `trials`, `matches` and `probability`. The last column is a specified null probability. `matches.tsv` adds the inclusive upper binomial tail and its Benjamini–Hochberg adjustment over the supplied rows as one family.

## What the published evidence supports

### Regression and nested validation · P168

The [article](https://doi.org/10.1038/s41588-026-02697-6) reports tenfold validation using caret 7.0 and the R forest package 4.7. The authors’ [regression function](https://github.com/comp-med/seer-pqtl-elgh/blob/81413cefd32520d036c53f88e8c2922db55546c0/functions/tree_within_platform_corr.R#L29-L55) and [binary function](https://github.com/comp-med/seer-pqtl-elgh/blob/81413cefd32520d036c53f88e8c2922db55546c0/functions/tree_model_binary.R#L37-L64) split rows into ten consecutive groups. Within each training set they tune mtry over 2 and 3 using three folds repeated twice. Regression minimizes RMSE. Classification maximizes accuracy.

The check reads [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx) in workbook order. The response is the reported Spearman coefficient in `spear.seer`. Five available numeric summaries describe missingness, the fraction below the detection limit, mean, standard deviation and median. Published predictions and other correlations are excluded. Of 5,420 rows, 2,460 include a response and 2,960 have no reported response. Only complete rows enter the calculation.

We checked 500 trees per fit with explicit per-run seeds and serial execution. The five predictors, input order and seeds are choices for this check. The original selected matrix, Boruta decisions and parallel RNG state are unavailable here. The comparison tests the documented fitting and validation operations. It cannot reproduce an original paper estimate or establish predictive validity for a new cohort.

### Balanced classification and match counts · P086

The [article](https://doi.org/10.1038/s41588-025-02419-4) describes randomForest 4.7-1.2 with 1,000 trees, 675 predictors and equal within-tree class draws. A controlled three-class example checks that sampling rule, impurity importance, external predictions and all class votes. The original training matrix is outside this comparison.

**Discrepancy in Supplementary Table 6.** We compared the 30 aggregate rows in [ST6_RF_Statistics](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807868.1/41588_2025_2419_MOESM2_ESM.xlsx). Java and R used the reported sample sizes, match counts and null probabilities for a one-sided upper-tail test followed by Benjamini–Hochberg correction. Seventeen adjusted values agree with the table at printed precision. As a diagnostic only, adjusting the probability of exactly the observed count gives 29 agreements. The exact-count probability omits more extreme outcomes and cannot serve as an upper-tail p-value. This comparison does not establish which calculation produced the published table. Data row 26 differs by a factor of about ten under both calculations. Both checks and the printed column identify 28 rows below 0.05. Verify the original test and adjustment family before reusing the numbers.

### Repeated holdouts and thresholds · P017 and P220

* [P017](https://doi.org/10.1038/s41586-023-06955-z) describes caret, 70/30 partitions, 1,000 randomly sampled predictors and AUC. The figure reports 30 iterations. The numerical check uses controlled numeric inputs with 1,005 possible predictors, a new sample of 1,000 for each fit, stratified partitions and caret's rf backend. The paper does not specify that backend or the exact feature sampling schedule.
* [P220](https://doi.org/10.1016/j.ajhg.2025.08.013) describes a strict target-class vote cutoff above 0.99 and randomForest 4.6. Tests cover the threshold boundary and scoring on external numeric rows. No participant data or historical 4.6 runtime was used.

## Reproduce the checks

Use Python 3.11 or newer and [openpyxl](forest-model/requirements.txt). Install the R dependencies above where permitted. Save the two linked workbooks under `workbooks/` using the original filenames listed in [verify.py](forest-model/verify.py). The verifier checks both SHA-256 values and runs [the direct R regression and binomial checks](forest-model/reference.R) and [the classification checks](forest-model/classification.R) locally. Allow time for repeated fits. Use a new report filename.

```sh
python docs/literature/forest-model/verify.py --source workbooks --jar omicsmatic.jar --out comparison.json
```

The local Windows comparison used R 4.6.1, randomForest 4.7-1.2, caret 7.1.0 and jsonlite 2.0.0. R reported locale warnings and packages built under R 4.6.2. The comparator checks 35,827 numeric values in 13 comparisons. These include 2,460 held-out estimates, 22 inner scores, 11 selected mtry values, 60 match probabilities and adjusted values, and 33,274 values from controlled classification examples. The R classification checks reuse the recorded split membership, predictor names and seeds. Separate Java tests check the split algorithm, membership, stratification and strict probability boundaries.

The largest absolute difference divided by the larger of one and the reference magnitude was below 4 × 10⁻¹⁵. For small binomial tails and adjusted probabilities the verifier uses relative error with a denominator floor of 10⁻³⁰⁰. The regression example selected mtry 2 in all eleven fits and had a pooled held-out RMSE of 0.19833. This describes the analysis of the five selected public summaries only.
