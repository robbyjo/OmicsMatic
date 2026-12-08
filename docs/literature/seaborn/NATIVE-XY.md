# Native scatter, regression and density plots

The `seaborn` command reads a labelled TSV (plain or gzip) and writes a PNG and the coordinates used to draw it. Use a new output directory for each run.

```sh
omicsmatic seaborn regplot --input composition.tsv --x age --y proportion --hue cell_type --ci 95 --n-boot 1000 --seed 0 --out composition-regression
omicsmatic seaborn scatterplot --input pca.tsv --x PC1 --y PC2 --hue group --out sample-pca
omicsmatic seaborn kdeplot --input predictions.tsv --x predicted_age --hue cohort --facet celltype --col-wrap 7 --common-norm false --out age-densities
omicsmatic seaborn qqplot --input quantiles.tsv --x expected --y observed --out qq
```

**Scatter and Q–Q.** Supply PCA scores or quantile columns on the scale you want displayed. Apply any rank convention and logarithmic transformation before plotting. The identity line follows y = x over the range of the x column. `points.tsv` records the observations in each group.

**Regression.** The fit uses least squares within each hue group over 100 equally spaced points spanning its observed x range. `curve.tsv` contains fitted values. `band.tsv` records pointwise percentile bounds from resampling paired observations with replacement. The defaults are 1,000 draws and a 95% interval. The nonnegative integer seed fixes the NumPy-compatible resampling sequence. Use `--ci none` for a fit alone. A constant predictor produces a warning and the plot preserves the observations. [Regression API](https://seaborn.pydata.org/archive/0.12/generated/seaborn.regplot.html)

**Density.** `curve.tsv` contains the Gaussian density and evaluation grid for each group. The defaults are 200 points and a support extending three bandwidths beyond the data. Choose Scott, Silverman or a positive numerical `--bw-method`. Adjust bandwidth with `--bw-adjust` and domain with `--clip-min` or `--clip-max`. A weights column changes density and group mass. As in seaborn 0.12.2, support limits use the unweighted observations. `--common-grid true` puts groups on the same grid. With `--common-norm false`, each full density integrates to one before truncation. The default scales each by its share of the mass. [KDE API](https://seaborn.pydata.org/archive/0.12/generated/seaborn.kdeplot.html)

**Facets.** `--facet` gives each level an independent axis. `panels.tsv` maps original labels to panel directories and supplies observation counts. Each panel contains its curve table and full-size figure. The combined figure wraps at `--col-wrap` and paginates beyond 24 panels. For historical Matplotlib rendering, use the [original adapter](ORIGINAL.md).

**Warnings and recovery.** Read `WARNINGS.md` and `analysis-status.json` before interpreting results. Verify row counts after missing-value exclusions. For exit 3, restore the missing input. For exit 2, correct the reported column, option, weight or numerical range. Rerun in a fresh directory. A group with insufficient variation can produce an empty curve within a completed plot.

The [coordinate comparison](NATIVE-XY-COMPARISON.json) records input hashes, coordinate differences and product hashes. Its verifier compares native values with the coordinates actually drawn by seaborn. The [private custody receipt](NATIVE-XY-RETENTION.json) identifies the recoverable measured inputs and plots. [Verification script](../../../tools/literature/seaborn/native_xy_compare.py)
