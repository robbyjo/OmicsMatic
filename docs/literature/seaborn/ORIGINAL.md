# Original seaborn plotting

`seaborn original` runs an installed seaborn 0.12.2, 0.11.2 or 0.11.1 under the headless Matplotlib Agg backend. It writes the figure and exports the numerical coordinates that Matplotlib actually drew. The release is checked before the first plot. The [runtime receipt](ORIGINAL-RUNTIME.json) identifies Python and all 20 wheels. The [source check](ORIGINAL-SOURCE.json) compares the modules in each seaborn wheel to its upstream Git tag. The checks found 26 byte-identical Python modules in each 0.11 wheel and 55 in the 0.12.2 wheel. The two 0.11 wheels also contain four Python files absent from their tagged repository trees (apionly.py, external/six.py, linearmodels.py and timeseries.py). Every numerical plotting module used here matched its tag. The three distributions carry the BSD 3-Clause license.

## Run a figure

```sh
java -jar omicsmatic.jar seaborn original --kind regplot --release 0.12.2 \
  --input mouse-composition.tsv --x age --y proportion --ci 95 --n-boot 1000 --seed 0 --out mouse-regression

java -jar omicsmatic.jar seaborn original --kind displot --release 0.12.2 \
  --input clock-estimates.tsv --x predicted_age --hue cohort --facet celltype --col-wrap 7 \
  --facet-height 1.7142857142857142 --aspect 1 --line-width 2 --common-norm false \
  --share-x false --share-y false --out clock-kdes

java -jar omicsmatic.jar seaborn original --kind relplot --release 0.11.2 \
  --input pca.tsv --x PC1 --y PC2 --hue SUPERPOP --out population-pcs

java -jar omicsmatic.jar seaborn original --kind clustermap --release 0.11.1 \
  --input abundance.tsv --row-label gene --method average --metric euclidean --out clustered-matrix
```

The input is a tab-separated table with unique headers, optionally gzip-compressed. Each observation occupies one row. Numeric plotting columns accept finite values or standard missing-value markers. The adapter reports the number of incomplete rows excluded. It treats hue and facet columns as categorical labels in observed order. Use `--hue-order` with `displot` to specify the order explicitly. Supply a named seaborn palette or assign one color per ordered hue group with a comma-separated `--palette`.

| Kind | Upstream call and outputs |
|---|---|
| `regplot` | `sns.regplot` with the original least-squares line and bootstrap confidence polygon. `points.tsv`, `curve.tsv`, and `band.tsv` retain the artist vertices, including polygon closure. The adapter defaults to seed 0 and records the supplied seed in the request. |
| `kde` | `sns.kdeplot` with optional groups, observation weights, bandwidth adjustment, support extension, shared support grid and density normalization. `curve.tsv` stores each plotted support/density pair. |
| `displot` | `sns.displot(kind="kde")` over the selected facet. `curve.tsv` records facet, hue, vertex index, support and density. `facet-limits.tsv` records the rendered x and y limits of each panel. The wrapper defaults to separate axis scales. Pass `--common-norm false` for independent normalization of each KDE as in the P009 notebook. |
| `scatter`, `relplot` | `sns.scatterplot` or its figure-level counterpart `sns.relplot(kind="scatter")`. `points.tsv` records the complete point coordinates and hue labels in draw order. |
| `qq` | `sns.scatterplot` of the two user-supplied quantile columns and a Matplotlib identity line. Supply theoretical or empirical quantiles already transformed to the desired axis scale. |
| `heatmap`, `clustermap` | `sns.heatmap` or `sns.clustermap` with optional row/column clustering, distance, linkage, z-score or range scaling. The first input field contains unique row labels by default. `matrix.tsv` contains the displayed values in rendered order. `row-order.tsv` and `column-order.tsv` include zero-based source indices. Enabled dendrograms also produce linkage TSVs with the SciPy child indices, merge distance and cluster size. |

Every successful run writes `figure.png`, `artists.json` and the request under `original/`. A missing or mismatched Python environment returns code 3 with `WARNINGS.md`. Set `--python` to an environment containing the requested release plus compatible pandas, NumPy, SciPy and Matplotlib, then retry with a fresh output directory. Missing data, invalid weights, unresolved columns or unreportable plots return code 2 with diagnostics. Read warnings for singular distributions, dropped observations and constant predictors before using the resulting curves.

## Qualification and recovery

The direct benchmark used measurements from 344 Palmer Archipelago penguins, including two with missing body measurements. It compared regression lines and bootstrapped bands, unweighted and weighted densities, species-specific scatter artists, and a figure-level KDE with island panels, independent axes and separate species densities. The RNA-seq benchmarks used 14,599 Drosophila genes and seven pasilla libraries. They compared 99 paired empirical quantiles and a 35-gene by seven-library matrix selected by a minimum count of 30 in every sample. The input matrix contains log2(1 + counts per million), calculated with the full library totals before gene selection. These two datasets independently exercise the software. The separate study evidence describes which archived paper figures or source data could be reproduced. [Palmer penguins data](https://allisonhorst.github.io/palmerpenguins/) · [pasilla data](https://bioconductor.org/packages/pasilla/)

The [comparison receipt](ORIGINAL-COMPARISON.json) lists the JAR hash, all 13 profiles per release, the number of scientific coordinates and the hashes of matching figures. All 39 PNGs matched byte-for-byte, and all 34,179 scientific values matched exactly. The benchmark checks each matrix label, normalized cell, linkage merge, row/column order, plotted point, density value, regression band vertex, scatter hue, facet limit and PNG pixel for the applicable profile. The request and original calls use the same historical dependency versions. Eight separate checks exercise unavailable and mismatched runtimes, invalid parameter combinations, missing input columns, singular density, invalid weights, a singleton cluster dimension and a constant regression predictor.

Use the exact restore commands in the [generation-verified reference inventory](ORIGINAL-REFERENCES.json). They cover three Python source wheels, the open Palmer penguin table and the existing pasilla table. The [private custody receipt](ORIGINAL-RETENTION.json) records full archive and member readback for the measured plotting data and scientific products. The historical Python environments remain available at `$HOME/.local/opt/omicsmatic/seaborn/<release>/bin/python` on the authorized Linux host.

The reconstruction scripts live in [tools/literature/seaborn](../../../tools/literature/seaborn). Run `original_install.py WORK PYTHON3.8.8 INSTALL_PREFIX` with a current Python driver containing pip with `--python` support. Then run `original_source.py WORK`, restore the two public data tables beneath `WORK/refs`, and run `original_data.py WORK` under the historical Python. Use that release's interpreter for each direct reference `original_direct.py WORK WORK/direct/RELEASE`. Finally run `original_compare.py WORK CLI_JAR` under one of the pinned environments with the three release interpreters available at the location above. Limit OpenBLAS and OpenMP to one thread for both direct and packaged checks. [seaborn 0.12 regression API](https://seaborn.pydata.org/archive/0.12/generated/seaborn.regplot.html) · [seaborn 0.11 distribution API](https://seaborn.pydata.org/archive/0.11/generated/seaborn.displot.html)
