# Partial least squares regression

`sklearn pls` fits dense partial least squares regression with one or more numeric responses. The model extracts latent components shared by the predictors and responses. Use the same fitted centering, scaling and rotations for new observations by supplying a prediction matrix in the same invocation.

```text
java -jar omicsmatic.jar sklearn pls --matrix training-X.tsv.gz --response training-Y.tsv --predict held-out-X.tsv.gz --components 10 --scale true --reference-version 1.3.0 --out pls-results
```

Each tab-separated table begins with a header whose first cell is `sample`. The remaining header cells identify predictors or responses. Labels are matched exactly, including leading zeros. The response matrix must contain exactly the training sample IDs and may use a different row order. The prediction matrix must contain exactly the training predictor names and may use a different column order. All observations used for fitting or prediction must be finite. Without `--predict`, the predictions describe the training set.

The default is native Java, with two components, centering, unit sample-standard-deviation scaling of both X and Y, a 500-iteration maximum per component, a squared X-weight convergence tolerance of 1e-6, and the scikit-learn 1.7.1 coefficient convention. With `--scale false` both matrices are centered only. To run the original estimator use `--python /path/to/python` and specify its exact supported scikit-learn version. The CLI supports 1.3.0, 1.3.2 and 1.7.1. [Upstream estimator](https://scikit-learn.org/stable/modules/generated/sklearn.cross_decomposition.PLSRegression.html)

For example, the tested general-purpose 1.3.2 runtime uses CPython 3.10.17. With that interpreter available on Linux, the following creates an isolated environment. Pass its Python path to the CLI with `--python .venv-pls/bin/python --reference-version 1.3.2`.

```sh
python3.10 -m venv .venv-pls
.venv-pls/bin/python -m pip install scikit-learn==1.3.2 numpy==1.26.4 scipy==1.13.1 joblib==1.4.2 threadpoolctl==3.5.0
```

The same NumPy and SciPy versions were used for 1.7.1. The brain-atlas comparison used scikit-learn 1.3.0 with NumPy 1.24.4 and SciPy 1.10.1, matching the versions listed in the authors' repository. If installation is unavailable, the Java engine can perform the fit. Requesting the absent original engine records SKIP3. [General runtime sources and hashes](PLS-RUNTIME-SOURCES.json) · [Brain-atlas software and source records](P024-PLS-REFERENCES.json)

## Outputs

| Files | Interpretation |
| --- | --- |
| `predictions.tsv`, `prediction-scores.tsv` | Predicted responses in their original units and projected predictor coordinates. Rows follow the prediction input. |
| `x-scores.tsv`, `y-scores.tsv` | Training scores from successive deflation steps. The training Y scores can differ from simply projecting the original Y matrix through the Y rotations. |
| `x-weights.tsv`, `y-weights.tsv`, `x-loadings.tsv`, `y-loadings.tsv`, `x-rotations.tsv`, `y-rotations.tsv` | Latent model matrices with component columns in extraction order. |
| `coefficients.tsv`, `x-scaling.tsv`, `y-scaling.tsv` | Coefficients with one row per response and one column per predictor, plus training means and scales. The Y mean supplies the intercept when predictors are centered. |
| `vip.tsv`, `iterations.tsv` | Variable importance in projection (VIP) per predictor and iterations per extracted component. |

The 1.3.x coefficients apply to centered and, if requested, scaled X. The 1.7.1 coefficients already include the reciprocal predictor scales and apply to centered X. The estimator predictions use the appropriate convention automatically. To reproduce predictions from the saved tables, multiply the prepared X by the transpose of the coefficients and add the Y means. [1.3.2 estimator source](https://github.com/scikit-learn/scikit-learn/blob/1.3.2/sklearn/cross_decomposition/_pls.py) · [1.7.1 estimator source](https://github.com/scikit-learn/scikit-learn/blob/1.7.1/sklearn/cross_decomposition/_pls.py)

For VIP, each component contributes its squared X-score norm times its squared Y-loading norm. A variable receives the fraction of that contribution given by its squared, normalized X weight. VIP is the square root of the resulting fraction of total explained response variation multiplied by the predictor count. This produces one aggregate VIP per predictor for a multiresponse fit. A constant response matrix yields undefined VIP. [VIP method](https://pmc.ncbi.nlm.nih.gov/articles/PMC6468483/)

**Warnings and required actions**

- **SKIP3** identifies a missing input, interpreter or exact package release. Restore the named file or supply a compatible interpreter with the specified release installed.
- **FAIL2** identifies invalid numeric values, mismatched labels, a component count outside the release-specific range or a numerical failure. Correct the reported cause and rerun in a fresh output directory.
- A fit may reach its iteration limit or exhaust the response variation before extracting all requested components. Inspect `WARNINGS.md` and `iterations.tsv` before interpreting those components. Check the response and predictor variation, reduce the component count or increase `--max-iterations` as appropriate.
- For PLS discriminant analysis, supply the paper's numeric class encoding. A model trained on scalar group codes produces a continuous response. Any classification rule and its validation must be specified separately. Make cross-validation splits at the independent sampling unit and fit preprocessing on the training data for held-out prediction.

The manifest records the input digests, effective options, reference release and prediction source. The optional upstream engine also writes `runtime.json` with the package versions.

## Comparisons with published studies

**P014, metabolite profiles from early human sites.** The paper's supplement identifies 100 metabolites for 24 samples across five categories. Two native PLS components placed all 24 samples within their published Figure 2 markers. All 20 published VIP scores agreed within 5.03 × 10⁻⁹. In a separate PCA check, all 200 published loadings agreed within 3.25 × 10⁻¹¹. Re-ranking all 5,818 named metabolites by raw variance recovered only six of the published 100. Use the published 100-feature list and record the group codes to reproduce the figure. [P014 data, reconstruction and limits](P014-PLS.md)

**P024, immune-cell predictions in a human brain atlas.** Aggregating the 148,049 released cell predictions recovered the two correlations printed in Supplementary Fig. 15b, 0.626 for the neural network and 0.908 for PLS. These are correlations between the two predicted outcomes, Braak stage and dementia. Using actual outcomes, the released PLS predictions had a Braak correlation of 0.565 across 685 eligible donors and dementia balanced accuracy of 0.578 across 655 eligible donors. The cell-expression matrix bundled with the predictions is a placeholder. The curated training matrix and original donor split indices are needed for a cell-level training rerun. [Published prediction comparison](P024-PUBLISHED-PREDICTIONS.json) · [Source and cohort checks](P024-PLS-REFERENCES.json)

We also fitted two independent ten-component models using actual mean immune-cell expression for the 653 donors with both observed outcomes and at least five immune cells. With 20 donor-held-out folds per model, Java agreed with scikit-learn 1.3.0 within 6.24 × 10⁻¹³ over 2,612 predictions. Using all 17,265 available gene columns gave Braak correlation 0.608 and dementia balanced accuracy 0.648. Selecting 10,000 genes by mean expression within each training fold gave 0.614 and 0.689. These numbers describe the donor-level reanalysis. A separate public cell-expression resource links 141,000 eligible immune cells to clinical donor annotations for an independent cell-level analysis. The authors' original training folds are unavailable. [P024 methods, metrics and limitations](P024-PLS.md) · [Public cell-data eligibility](P024-PUBLIC-INPUTS.json)

The regression controls compare all output tables with a separate estimator run, including held-out data with reordered features, multiresponse and univariate fits, collinear predictors, constant responses and iteration-limit warnings. Across 18 cases from three scikit-learn releases, the largest native absolute difference over 8,826 numerical fields was 4.45 × 10⁻¹⁴. Missing and malformed input tests check for prominent warnings, distinct exit codes and absence of partial predictions. [Control results](PLS-CONTROLS.json) · [Packaged CLI and local tests](PLS-LOCAL.json)
