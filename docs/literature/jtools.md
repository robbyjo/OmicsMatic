# Regression coefficient plots in Java

Use `jtools plot-summs` to draw estimates and two-sided normal Wald intervals for one fitted model. It writes a scalable chart to `plot.svg` and a full-precision table to `plot.tsv`. The plotter runs in Java. The optional checks below use R.

## Plot your own estimates

Supply a tab-separated file with one header line. For example, save these rows as `coefficients.tsv`.

```tsv
term	estimate	se
(Intercept)	0.80	0.18
groupB	-0.31	0.12
age	0.04	0.02
```

```sh
java -jar omicsmatic.jar jtools plot-summs --input coefficients.tsv --out chart
```

Set `--title` to name the model. Use a new output directory for each call.

- Supply finite estimates and positive standard errors on the fitted scale. The optional `component` column selects `mean` by default. Use `--component NAME` to change it. Each term must be unique within the selected component.
- The default omits `(Intercept)` and `Intercept`. Use `--omit a,b` to replace this list. Alternatively, use `--terms names.tsv` with columns `term` and `label`. List exact term names from top to bottom. Repeated labels share a display row. The table retains one line per term and counts `y` from 1 at the bottom.
- Each limit is the estimate plus or minus the normal critical value times `se`. Use `--level 0.90` for a 90% interval. The default is 95%. With `--exp true`, the plotter exponentiates the estimate and limits and moves the reference from 0 to 1. The table retains `se` on the fitted scale. Only exponentiate when meaningful for your model.

**Check warnings before interpreting the chart.** Read `WARNINGS.md` when present. Exit 3 means a required file was missing. Supply it and retry. For exit 2, check the column names, model component, factor coding, term list, numeric range and destination. No plot should be used from a failed run. Long labels have tooltips and remain complete in the table.

## Compare the two P137 models

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) reports using [jtools](https://cran.r-project.org/web/packages/jtools/refman/jtools.html#plot_summs) for its regression displays. The [Figure 5 script](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R#L16-L75) specifies the terms and display order. The catalog keeps the version field empty because the article does not name a release.

From the repository root, substitute your built JAR path. The first command fetches five public study files at a fixed revision and verifies their SHA-256 hashes. It treats the authors’ scripts as text. Omit `--fetch` to use a verified local copy.

```sh
python -B tools/literature/jtools/check_figures.py inputs --fetch
java -jar omicsmatic.jar study-regression betareg --profile wgs --input inputs/wgs.txt --out wgs
java -jar omicsmatic.jar jtools plot-summs --profile wgs --input wgs/coefficients.tsv --out wgs-range
java -jar omicsmatic.jar study-regression betareg --profile ffpe --input inputs/ffpe.txt --out ffpe
java -jar omicsmatic.jar jtools plot-summs --profile ffpe --input ffpe/coefficients.tsv --out ffpe-range
```

**Review exclusions.** The released FF-WGS example used 495 observations. The FFPE-PS example used 82 of 92. Ten rows lacked both `Purity` and `PropBurden`. Review `excluded.tsv` and the factor references in `design.tsv` in the regression output before comparing estimates.

The profiles use the logit mean model and 95% intervals. Use `--title` and `--view` to customize them. For other options use the generic command.

| View | FF-WGS marks | FFPE-PS marks | Terms displayed |
| --- | ---: | ---: | --- |
| `main` | 5 | 3 | Named effects in the order given by the authors |
| `range` (default) | 7 | 5 | Main terms plus the smallest and largest fitted patient coefficients |
| `full` | 33 | 13 | Mean coefficients in input order except `(Intercept)` and `(phi)` |

The published script names C518 and C519 for FF-WGS and C537 and C550 for FFPE-PS. The Java profile finds those same extremes on the released inputs. On a different dataset it selects extrema among the supplied nonreference `Patient=` terms, preserving the first tie. Coincident extrema appear once. Each selected patient has a separate mark on the shared row. **Intervals do not account for selection of the extrema.** Changing the displayed terms leaves the fitted model unchanged.

## Reproduce the checks

The [comparison record](jtools/RESULTS.json) lists sources, hashes, package versions, tests and numerical errors. For independent checks use R with jtools 2.3.2, ggplot2, broom, betareg, lme4 and lmerTest, and put [jtools 2.3.0](https://cran.r-project.org/src/contrib/Archive/jtools/jtools_2.3.0.tar.gz) in a separate R library. Replace `LIB_230` with that library directory. Both checks used R 4.6.1 and the same modern dependencies. Some Windows binaries were built under R 4.6.2. Both configurations loaded successfully. These checks do not establish the exact environment used by the authors.

```sh
Rscript --vanilla tools/literature/jtools/reference.R inputs current
Rscript --vanilla tools/literature/jtools/reference.R inputs archive LIB_230
python -B tools/literature/jtools/compare.py omicsmatic.jar inputs current archive checked
```

If the inputs or R packages are unavailable, skip the reference comparison until they can be restored. The plotter itself only needs the coefficient table. Inspect `checked/summary.json` after a successful comparison.

The checks compare 83 plotted estimates and interval endpoints in nine views with data from both releases’ rendered plot layers. They verify the selections, labels, row order, SVG locations and reference line. Six views use the two Java beta regressions. One follows the [Extended Data 10a selection](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/3.fig.immune_infiltration.R#L83-L102) using nine fixed effects supplied by a separate R mixed model. Two additional views test 90% exponentiated intervals. Missing input and a mismatched profile exercise failure handling.

This implementation covers single-model coefficient displays. Other jtools methods, the R mixed-model fit, the original graphic theme and full study reproduction remain outside this check.
