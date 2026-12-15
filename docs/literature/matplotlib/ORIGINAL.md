# Matplotlib original renderer

`matplotlib render-original` invokes the installed Matplotlib package, selects the noninteractive Agg backend and saves a figure through the original SVG, PDF or PNG writer. Each output includes the geometry read back from the Matplotlib artists. The figure is drawn locally. [Matplotlib 3.8 backend guide](https://matplotlib.org/3.8.0/users/explain/figure/backends.html) · [Original figure exporters](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.figure.Figure.savefig.html)

## Examples

A horizontal forest plot accepts the estimate and its absolute lower and upper bounds. Supply one row per estimate. `--invert-y true` places the first observed outcome at the top.

```sh
java -jar omicsmatic.jar matplotlib render-original \
  --input effects.tsv.gz --kind errorbar --x estimate --y outcome --y-type category \
  --error-axis x --lower ci_lower --upper ci_upper --series cohort --invert-y true \
  --xlabel "Effect estimate" --format pdf --python /path/to/python --out forest
```

A horizontal grouped bar chart accepts one precomputed value per feature and cohort. Zero values are retained. To reproduce a reported version, supply `--expected-version` and a Python environment containing that exact edition.

```sh
java -jar omicsmatic.jar matplotlib render-original \
  --input importance.tsv --kind bar --orientation horizontal --bar-mode grouped \
  --x importance --y feature --y-type category --series ancestry --invert-y true \
  --format svg --svg-fonttype none --expected-version 3.8.0 \
  --python /path/to/python --out feature-importance
```

## Input and plot semantics

Use UTF-8 TSV or gzip TSV with a single header row. `--x` and `--y` name columns. Numeric measurements must be finite. Set `--x-type category` or `--y-type category` explicitly for categorical axes. Categories and series retain their first appearance across the entire table. Repeated category labels refer to the same axis position. A custom `--colors FILE` has header `series<TAB>color` and one unique row for every observed series. Color values are passed to Matplotlib. Otherwise the renderer uses the release's default color cycle.

| Kind | Original artist | Data supplied by the caller |
| --- | --- | --- |
| `scatter` | `Axes.scatter` | One point per row. |
| `line` | `Axes.plot` | One line per series, connecting observations in source order. Sort the input beforehand for a time-ordered curve. |
| `bar` | `Axes.bar` or `Axes.barh` | One measured value per series and axis position. Vertical bars have numeric y values. Horizontal bars have numeric x values. Grouped bars share a total width of 0.8 coordinate units per position. Stacked bars accumulate positive and negative values from zero separately. Missing series/category combinations remain absent. |
| `interval` | `Axes.hlines` | Numeric x gives the left end and `--end` gives the right end. y chooses a coordinate or named track. The interval is rendered as supplied. A chromosome or coordinate-system conversion requires prior preparation. |
| `errorbar` | `Axes.errorbar` | Numeric point estimate along `--error-axis x|y` (default y). `--lower` and `--upper` give possibly asymmetric absolute limits that enclose each estimate. Multiple estimates at the same category are drawn at that category; supply separate positions when desired. |

Specify `--xlabel`, `--ylabel`, `--title`, `--legend true|false`, `--invert-x true|false` and `--invert-y true|false` as needed. Page size defaults to 6.4 by 4.8 inches at 100 DPI. SVG defaults to glyph paths. `--svg-fonttype none` retains text labels. PDF and PNG use their native writers. [Line](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.plot.html) · [Scatter](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.scatter.html) · [Horizontal bars](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.barh.html) · [Intervals](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.hlines.html) · [Error bars](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.errorbar.html)

## Reading and checking results

`plot.svg`, `plot.pdf` or `plot.png` is the original figure. `artists.tsv` retains one row for each source data row in its original order. `row` is one-based. `series`, `x_label` and `y_label` preserve group and category identifiers. `x` and `y` hold artist data coordinates before axis inversion. For bars these are the free endpoint and actual bar center, including any grouping offset. `base` records a bar’s origin. `lower` and `upper` are error-bar endpoints, and `end` is the right endpoint of a horizontal interval. `artist` identifies the upstream class and `color` is its RGBA color in hex notation. `runtime.json` records the actual releases, backend, series, category order, original warnings and figure SHA-256.

Exit 3 identifies a missing input, unavailable interpreter, unavailable package or mismatched release. Restore the input or select a Python installation with the required Matplotlib and NumPy editions. Exit 2 identifies malformed data or an invalid plot configuration. The status and warnings describe the offending field or option. Duplicate bars require a caller-defined aggregation. Missing uncertainty limits and nonfinite measurements must be resolved when preparing the input.

## Independent human-expression comparisons

The scientific control uses the 64 NCI60 human cancer cell-line profiles in ISLR 1.4, using the first 24 numbered expression features from its 6,830-feature source matrix. The scatter plot compares the first two features across profiles. The line plot uses mean expression by histology in source feature order. Bar panels show mean expression of the first two features for five histologies. The horizontal error-bar and interval panels show observed within-histology quartiles. These quartiles describe the source distribution. They are separate from the confidence limits supplied in the clinical forest-plot example above. [NCI60 original study](https://doi.org/10.1038/73432) · [ISLR release](https://cran.r-project.org/src/contrib/ISLR_1.4.tar.gz)

On the qualified JAR (SHA-256 `7383dca8551337120ecfdd7d2cce341e49fe47c64c98e4d904f1ed596483f0d8`), the seven configurations were rendered with Matplotlib 3.3.4, 3.5.1, 3.6.3, 3.8.0, 3.8.4, 3.9.2 and 3.9.4. All 49 saved figures were byte-identical to independent calls to the installed Matplotlib artists for the same release. Across 1,302 displayed rows and 3,024 numeric coordinates the largest absolute difference was 5.56 × 10⁻¹⁷. Four prerequisite and version checks returned exit 3. Seven invalid-data and option checks returned exit 2. Each provided a recovery diagnostic. All seven installed providers matched the official wheel sources for the axes, collection, line, patch, figure and Agg/PDF/SVG backend modules. [Original release history and source archives](https://pypi.org/project/matplotlib/#history)
