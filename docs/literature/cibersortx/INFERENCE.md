# Native relative cell-fraction estimates

The `cibersortx fractions` command estimates cell-type fractions in a bulk sample using a supplied signature matrix. It fits three linear ν-support vector regressions, standardizes expression over shared genes, discards negative cell-type weights, and selects the fit with the smallest reconstruction error. Each output contains the selected ν, fractions, correlation and RMSE. Optional quantile normalization acts on the entire mixture matrix before subsetting to shared genes. [Command guide](README.md) · [Published method and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC6610714/)

**Execution scope.** The native analysis uses a nonnegative, linear-scale signature and mixture, no batch correction, and zero permutations. A P-value of 9999 means the fit was untested. Leave the P-value filter unset when summarizing these results. Both catalog studies used B-mode correction, and the cortex study requested 100 permutations. Their released data and figures have separate checks. [Study comparisons](PAPERS.md)

## Numerical and biological checks

- **Public PBMC results.** The original published example contains eight mixtures and three cell types. Java reproduced the 24 published fractions and 24 reported diagnostics (P sentinel, correlation, RMSE) to within 9.70 × 10⁻⁹ on Windows. Linux also compared each fit with CRAN e1071, with and without preprocessCore quantile normalization. [Original example](https://github.com/omnideconv/omnideconv/tree/37fa19c0f31ebee9595882ef537a2364a405a92d) · [Package checks](BUILD.json)
- **Breast mixtures.** All 100 mixtures have deposited counts for eight major cell types and contain between 3,820 and 5,002 cells. The 2,655 shared signature genes produced the same selected ν as R in every mixture. Across the 800 fractions and 200 fit statistics, the largest absolute difference was 1.34 × 10⁻¹⁴. The independent R implementation uses e1071 1.7.17 for regression. The Java implementation reproduces R’s 64-significand-bit accumulation when scaling expression. Ordinary double accumulation changed the selected ν in two mixtures during development. [Deposited data](https://doi.org/10.5281/zenodo.17788679) · [Numerical comparisons](INFERENCE-COMPARISON.json)
- **Known composition.** Across the 100 mixtures, correlations between estimated RNA fractions and the deposited cell-count fractions ranged from 0.949 to 0.980 across cell types. Mean absolute errors ranged from 0.021 to 0.100 fraction units. The largest mean absolute error was for cancer epithelial cells. Each of the eight pure reference profiles had its source cell type as its largest estimate (0.913–0.992). [Per-class statistics and eight pure controls](INFERENCE-COMPARISON.json)

## Reproduce the checks

Restore the nine reference files to one directory using their individual generation-pinned restore commands. Run the verifier with a fresh working directory, the packaged JAR, Python 3, and an R installation containing e1071 and preprocessCore. Use a new path for the JSON report. [Input generations and checksums](INFERENCE-REFERENCES.json)

```sh
python3 -B tools/literature/cibersortx/inference_compare.py \
  --refs "$REFERENCE_DIR" --work "$WORK_DIR" --jar "$OMICS_JAR" \
  --report "$RESULT_JSON"
```
