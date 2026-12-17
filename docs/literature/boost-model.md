# XGBoost classification and report checks

Use `boost-model` with a numeric table whose rows are independent observations. The Java code validates inputs, plans balanced evaluation, computes metrics and checks the fitted output. A bundled script calls the original XGBoost Python package on aliased rows and columns. All modes write to a **new directory**. Replace `omicsmatic.jar` with the actual JAR path.

## Check the exit code first

| Status | Required action |
| --- | --- |
| **3 · SKIP3** | Restore the indicated input or choose a Python environment with the dependencies below. If installation is unavailable, leave that fit skipped. Report checks still work in Java. |
| **2 · FAIL2** | Check the diagnostic, column names, finite numeric ranges, class counts and options. Fix the problem before trying a fresh output path. |
| **0** | Check `analysis-status.json`, the manifest and any `WARNINGS.md`. Inspect zero-gain fits and changed versions. Training AUROC is optimistic and unsuitable for estimating generalization. |

An unavailable dependency or failed fit publishes no partial analysis. The tool does not install packages. Use separate, permitted environments for the two sets of pinned versions. With CPython 3.10.13 on Windows, run the following from the repository root.

```powershell
python -m venv .venv-holdout
.venv-holdout\Scripts\python.exe -m pip install -r docs/literature/boost-model/requirements.txt
python -m venv .venv-balanced
.venv-balanced\Scripts\python.exe -m pip install -r docs/literature/boost-model/requirements-balanced.txt
```

On Unix, use the environment's `bin/python` path. Only the worker needs these packages. Use `--python` to select its interpreter. The default worker timeout is 1,800 seconds per invocation. Increase `--timeout` for larger fits.

## Tables and scoring

Supply UTF-8 TSV or `.tsv.gz`. Start training rows with `id` and `response`, followed by unique numeric predictor names. Each class needs at least two observations. The optional prediction table starts with `id` and contains exactly the same predictors in any order. Use unique IDs across both files. Remove missing values or prepare imputations independently of evaluation. Responses cannot be blank or `NA`. Values must remain finite and nonzero values must survive conversion to float32.

For binary responses, specify `--positive`. The indicated label becomes C2. Multiclass labels use Java string order. Check `labels.tsv`. A prediction is the highest probability class with ties going to the first column. Float32 probabilities are checked for a sum within 0.00001 of one and then normalized in double precision. Undefined precision and F1 for uncalled classes use zero. A split without every class in both partitions fails.

### Stratified holdout

```text
java -jar omicsmatic.jar boost-model fit --input coordinates.tsv --predict external.tsv --python .venv-holdout\Scripts\python.exe --out heldout
```

The default is the stratified 80/20 split from [P083](https://doi.org/10.1038/s41588-026-02756-y), using scikit-learn 1.5.2 with seed 42. XGBoost 1.7.4 fits 100 histogram trees with multiclass probabilities for three or more classes. See the [released split and fit](https://github.com/theislab/archmap_data/blob/d28e7eaad28d7c52f1cb0bcdb7ba996b175cf05c/mapping/classifiers/classifiers.py#L241-L268). The same fitted model scores held-out and optional external rows. No study embeddings, pretrained classifier, or label encoder are loaded. This interface takes prepared coordinates.

Use `--test-fraction`, `--trees` and `--seed` to change the design. The optional `--split native` apportions a target ceiling of the test count by class with at least one member in each partition. It uses a different random generator and can select different rows.

### Balanced evaluation and tuning

```text
java -jar omicsmatic.jar boost-model tune --input matched.tsv --positive yes --python .venv-balanced\Scripts\python.exe --out tuning
java -jar omicsmatic.jar boost-model balanced --input numeric.tsv --positive yes --ratio 4 --trees 200 --predict separate.tsv --python .venv-balanced\Scripts\python.exe --out ensemble
```

**Tune on a separate matched table.** Matching is external. Equal counts alone do not establish matching. `tune` ranks 50, 100, 200 and 300 trees by **training AUROC**, choosing the smallest maximizing count in `tuning.tsv`. Set `--trees` explicitly in the next command. The 200 in the example is the [released factory default](https://github.com/astrazeneca-cgr-publications/milton-release/blob/430fb8695453aca6e96c9de20c9bdc1899f34410/milton/analysis.py#L595-L607). Both commands use XGBoost 1.7.3, depth 5, learning rate 0.05, gamma 0.7, minimum child weight 1 and L1 penalty 0.5. For reproducibility, the worker uses one thread and the specified seed. Selecting features or tree counts on evaluation rows biases performance.

[P250](https://doi.org/10.1038/s41588-024-01898-1) describes four members in model prediction and nineteen in the feature importance section. Choose `--ratio` explicitly. With n positives and ratio r, each repeat draws r × n distinct negatives alongside every positive. Folds preserve the ratio even if n is not divisible by the fold count. Each fold partitions its training negatives into r disjoint blocks. Each member trains on a block and all training positives, and scores the same held-out rows. Across repeats, samples may recur. At most 10,000 validation fits and 50 million expanded validation row indices are allowed.

- `metrics.tsv` retains scores per member, their unweighted means per fold, unweighted means across folds and the median across repeats. Defaults are `--folds 5 --repeats 10`. This follows the article's metric ordering. The [released library](https://github.com/astrazeneca-cgr-publications/milton-release/blob/430fb8695453aca6e96c9de20c9bdc1899f34410/milton/classification.py#L144-L151) also supports averaging probabilities, which can give different scores.
- With `--predict`, a separate fit on all sampled rows per repeat produces external probabilities. These runs have fold and member zero. Only these fits enter `refit_mean`. They are excluded from validation and mean gain.
- This command covers classification on prepared data. It excludes clinical matching, Boruta selection, model deployment and reconstruction of individual study predictions. The [P023](https://doi.org/10.1038/s41586-025-09866-3) regression and recursive elimination task uses the separate BoostRFE workflow.

## Output files

`split.tsv` and `models.tsv` give the row assignments and purpose of each fit. `versions.tsv` records the actual software versions. `gain.tsv` reports normalized gain by run and feature, including zero for unused features. The balanced validation mean weights each fitted member equally. For validation fits, `probabilities.tsv` contains one row per class and observation. External observations have a blank observed field. `report.tsv` gives precision, recall, F1 and support by class with macro and weighted averages. Binary `metrics.tsv` adds AUROC, average precision, sensitivity (recall), specificity, precision, F1 and balanced accuracy.

## Published reports

```text
java -jar omicsmatic.jar boost-model report --input classifier_xgb_report.csv --out checked
```

This Java-only mode expects full-precision UTF-8 CSV with header `,precision,recall,f1-score`. Include class rows followed by `accuracy`, `macro avg` and `weighted avg`. The string `NA` here is a literal report label. `summary.tsv` separates recomputed macro scores from reported values. The checker tests the harmonic mean for each class, macro averages, repeated accuracy and accuracy versus weighted recall within 1e-12. The P083 files omit support counts and actual predictions. **The underlying precision, recall, accuracy and weighted F1 cannot be independently established from these CSVs.**

The [retina reports](https://github.com/theislab/archmap_data/tree/d28e7eaad28d7c52f1cb0bcdb7ba996b175cf05c/mapping/classifiers/models/retina) each contain 31 labels. Recomputed macro F1 is 0.807998 for XGBoost and 0.811358 for nearest neighbours. The [P250 Figure 3 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/41588_2024_1898_MOESM6_ESM.xlsx) contains 1,299 AUROC differences in each of sheets `3f_left` and `3f_right`. All 2,598 match subtraction to within 1e-12. This verifies published arithmetic only. No private individual records were used.

## Repeat the comparisons

Use the three public files named in [verify.py](boost-model/verify.py). Save the two CSVs with the prefix `p083-` and the workbook as `supp6.xlsx` in a separate directory. The verifier checks their SHA-256 digests. Use a driver Python with openpyxl and the two pinned environments above.

```text
python docs/literature/boost-model/verify.py --jar omicsmatic.jar --inputs study-files --holdout-python .venv-holdout\Scripts\python.exe --balanced-python .venv-balanced\Scripts\python.exe --out verification.json
```

The verifier independently refits 216 models on deterministic numeric fixtures. It checks the scikit-learn split, native split predictions, gains, class reports, AUROC grid, disjoint negative blocks, per-fold and per-repeat summaries, and external refits. Across 23,577 numerical comparisons, the largest observed absolute difference was 2.23 × 10⁻¹⁶ or less. These checks establish software behavior on the specified inputs. Study-wide performance would require the original matrices, matching, feature selection and split assignments.
