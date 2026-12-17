# DIRECT-NET numerical operations for P153

[P153](https://doi.org/10.1038/s41588-026-02695-8) compared existing human single-cell datasets. The command reproduces the count aggregation and boosted regression used in the [released benchmark notebook](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/GM12878/DIRECTNET/DIRECTNET.250213.ipynb) on prepared numerical inputs. It also implements the pooled gain classification and the released precision-recall calculation in Java. Use one historical cohort and one comparison at a time.

**Check the status before interpreting output.** SKIP3 means an input, executable or required R package is missing or cannot be loaded. Restore the named prerequisite in a permitted environment. If installation is disallowed, skip the fit. The two numerical review commands run without R. FAIL2 means a calculation or input check failed. Read `WARNINGS.md` and `analysis-status.json`, correct the issue and rerun in a new directory. Even on success, check `runtime.log`, model exclusions and any warnings.

## Fit on supplied numeric observations

Use tab-delimited UTF-8 text. Use anonymous identifiers consisting of letters, digits, underscores, dots or hyphens, beginning with a letter, digit or underscore. Reserve `NA` for missing data. Supply complete tables.

| Argument | Required input |
| --- | --- |
| `--input` | One row per observation, beginning with `cell`, `cluster`, then one or more numeric embedding columns. The notebook uses precomputed WNN UMAP coordinates. Layout order determines within-cluster indexing. |
| `--counts` | One row per cell beginning with `cell`. Include the named response and predictor columns, with nonnegative integer values. The set of cells must match the layout. |
| `--pairs` | Columns `response`, `predictor`. Include the complete preselected predictor set for each response in model order before any evaluation subset. Cross-role identifiers and duplicate pairs are rejected. |

The paper reports DIRECT-NET 0.0.1. Table S1 lists a default window of 250 kb. The study notebooks set a different window of 1 Mb. This command consumes the existing candidate sets and identifiers as supplied. It does not construct candidate sets, load raw assays, compute embeddings, perform genomic mapping or recommend interventions. Reconcile any identifier aliases upstream.

```sh
java -jar omicsmatic.jar direct-net fit --input layout.tsv --counts counts.tsv --pairs pairs.tsv --overlap notebook --rscript /path/to/Rscript --library /path/to/library --out result
```

Substitute the installed JAR and R executable. The tested calculation uses R 4.6.1, FNN 1.1.4.1 and XGBoost 1.7.9.1. The two package versions are checked. The paper does not pin those exact dependency versions. The adapter uses the older XGBoost R interface with one thread. Confirm the versions in `runtime.tsv`. Use `--timeout` in seconds for a longer calculation.

### Installation where permitted

From R, create a private library and install FNN, Matrix, data.table and jsonlite there if needed. Verify the FNN version. The archived XGBoost build tested on 64-bit Windows is [available from CRAN](https://cloud.r-project.org/bin/windows/contrib/4.3/xgboost_1.7.9.1.zip) with SHA-256 `757d085585946a5ccdcbe78957722c76669fc53187bd42dc6edde873e84d826e`. Check the digest before using the archive. In an R session where you have set `lib` to your chosen directory and `archive` to the verified local file path, run the following.

```r
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
install.packages(c("FNN", "data.table", "jsonlite"), lib = lib, repos = "https://cloud.r-project.org")
install.packages(archive, lib = lib, repos = NULL, type = "win.binary")
stopifnot(packageVersion("FNN") == "1.1.4.1", packageVersion("xgboost") == "1.7.9.1")
```

The Windows test produced a package build warning for FNN, built with R 4.6.2. The numerical checks passed on R 4.6.1. The archived Windows package is separate from the current CRAN release. Other operating systems require their own compatible builds. None are bundled.

### Study choices worth checking

The adapter resets the seed to 123 for each cluster. It pools all observations in clusters of 50 or fewer. Larger clusters use FNN with 49 neighbors plus the observation itself. A new group passes only if the shared count with each preceding accepted group is strictly below 25. The trial count follows the notebook loop bound of cluster size divided by 25.

**The last trial matters.** The notebooks save an attempted neighborhood before testing the overlap. If the last attempt is rejected, that trial still appears in the matrix used for fitting. The required `--overlap notebook` choice reproduces this. The sensitivity option `--overlap accepted` keeps only accepted groups. Review `neighborhoods.tsv` and `memberships.tsv` to see which rows contributed.

The model sums the responses in each group, counts positive predictor observations and applies no size-factor normalization. It fits 100 squared-error rounds with learning rate 0.3, depth 6, minimum child weight 1, full sampling of rows and columns and L2 regularization 1. It uses the supplied response, with no early stopping or correlation rescue. Constant responses and fits with no splits are identified in `models.tsv`. Excluded predictors receive no imputed gain. Empty fits issue warnings. Runtime failures stop the analysis.

## Review gains or a released curve without R

```sh
java -jar omicsmatic.jar direct-net classify --input result/gains.tsv --out classes
java -jar omicsmatic.jar direct-net benchmark --input pr_table.txt.gz --out curve
```

`classify` uses columns `response`, `predictor`, `gain`. Use positive split gains that sum to one per response within 0.000001. The high threshold is the larger of 0.001 and the median of all gains. The low threshold is the smaller of 0.001 and the first quartile. Both use R type 7 interpolation across the entire run. `importance.tsv` reports HC above the high threshold, MC above the low threshold through the high threshold, and LC otherwise.

`benchmark` reads one full published precision-recall table and selects `DIRECTNET.Importance` using `ExperimentCellType`, `pred_uid`, `alpha`, `precision` and `recall`. Preserve the initial Inf, NA, 0 row and the terminal recall-one row. The [authors' metric code](https://github.com/EngreitzLab/CRISPR_comparison/blob/aeed36489217f5ee442e96f4923d505bee01c7be/workflow/scripts/crisprComparisonBootstrapFunctions.R) drops the last point before integrating. Use a left rectangle to the first finite point and trapezoids thereafter. The command also reports the first retained threshold at or above 70% recall, or NA when unavailable. It does not reconstruct bootstrap intervals.

## Validate

Run [verify.py](direct-net/verify.py) with Python 3 and the same R setup. The verifier checks hashes before using the published aggregation function on synthetic matrices. It retrieves the notebook and summary files into temporary storage unless the pinned inputs are already in the source directory. No original cohort inputs are required.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --library /path/to/library --out new-check.json
```

The synthetic comparison reproduced 1,090 memberships, 15 reported gains and their classes. Notebook and accepted-only runs gave 22 and 19 groups. Three public curves totaling 20,905 rows reproduced the authors’ areas, precision and thresholds within 10⁻¹³. These two checks cover different data. The public summary comparison cannot establish that the original study measurements would produce identical fitted models.
