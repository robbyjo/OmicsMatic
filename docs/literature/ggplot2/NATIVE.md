# Native ggplot2 layers for omics and GWAS figures

`ggplot2 render` draws a Cartesian plot from a TSV or gzipped TSV, writes its numerical coordinates to `layer.tsv`, and saves a PNG. Supported geometries are point, line, step, tile, boxplot, violin, one-dimensional density, bar and col. For weighted counts, precomputed heights and a total-count overlay see [Native bars](BARS.md). The original R command supports additional geometries and layered specifications. [Original ggplot2 operations](ORIGINAL.md)

## Plot a quantitative measurement by category

```sh
java -jar omicsmatic.jar ggplot2 render --input expression.tsv \
  --geom boxplot --x cell_class --x-type factor --y expression \
  --y-transform log2 --out box-results
```

The first input row names the columns. `--x`, `--y`, `--group`, `--colour`, `--fill` and `--facet` map columns by name. Choose factor or numeric input with `--x-type`, `--y-type`, `--colour-type` or `--fill-type`. Factor axes and palettes support comma-separated level order. Explicit levels are particularly important for genes, numbered classes and author-defined ordering. Supply complete categorical positions and group labels. Blank numeric fields and `NA` represent missing coordinates. Scales accept identity, log2, log10, log1p, sqrt or reverse. Numeric limits use original units and apply before statistical calculations. Supply valid domain values when transforming expression.

```sh
java -jar omicsmatic.jar ggplot2 render --input retina.tsv \
  --geom tile --x gene --y cell_class --fill scaled_expression \
  --fill-type numeric --fill-low white --fill-high '#447241' \
  --tile-border white --out retina-tiles

java -jar omicsmatic.jar ggplot2 render --input precision-recall.tsv \
  --geom point --x median_recall --y median_precision --colour method \
  --xmin recall_q25 --xmax recall_q75 --ymin precision_q25 --ymax precision_q75 \
  --x-limits 0,1 --y-limits 0,1 --out performance
```

Each point interval takes the endpoints supplied in the input and draws an uncapped segment. Horizontal intervals precede vertical intervals in numbered layer tables. Discrete tile axes use category centers spaced one unit apart. A numeric tile axis uses the smallest positive distance between its unique coordinates for the tile size. The two-stop numeric fill interpolates in CIELAB. `--colour-values` and `--fill-values` accept explicit hex colours for factor levels. The default native categorical palette and Java2D fonts are supplied by OmicsMatic. Numeric tick labels use the units of the original observations. Layer tables record their transformed coordinates. Use `--x-transform log1p` or `--y-transform log1p` for natural log of one plus the raw value. Zero maps to zero. Values at or below −1 produce `FAIL2` with the offending column and value. The continuous legend uses the same CIELAB ramp as the plotted marks. Numeric group and facet identifiers sort numerically. Use `--facet-levels` to give an explicit display order.

## Numerical definitions

- A vertical boxplot uses type-7 sample quantiles for its lower hinge, median and upper hinge. The default outlier fences extend 1.5 IQR from each hinge. Whiskers reach admitted observations and include the hinges. The result includes the original-order outlying values and notch endpoints, median ± 1.58 IQR/√n. An explicit `--coef` changes the fence multiplier. Multiple groups at the same categorical x coordinate are dodged. [ggplot2 boxplot statistics](https://ggplot2.tidyverse.org/reference/geom_boxplot.html)
- A violin uses a Gaussian kernel and the `nrd0` bandwidth on each group’s observed y range. Density uses the shared x range; `--adjust` multiplies the bandwidth for either geometry. The underlying estimator bins mass onto a 512-point extended grid, convolves with the Gaussian kernel and interpolates to 512 output coordinates. Violin widths are scaled by the maximum density in that facet. Groups need at least two observations. A collapsed density grid produces an actionable error. [ggplot2 violins](https://ggplot2.tidyverse.org/reference/geom_violin.html) · [R density](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/density.html)
- `--stat-version 4.0.3` pairs ggplot2 4.0.3 violin quantile rows with modern R density kernel coordinates. `--stat-version 3.4.2` pairs the historical ggplot2 rows with R 4.3.2 kernel coordinates. The latter pairing reproduces the historical release environment. Each quantile record is identified by the `quantile` field.
- A line connects observations by increasing transformed x within a panel and group, with input order retained at ties. A step uses the horizontal-then-vertical convention. Its exported data rows are the pre-drawing layer rows; a rendered step has additional corners. Grouped curves from binned study data take the supplied y values directly. [ggplot2 lines and steps](https://ggplot2.tidyverse.org/reference/geom_path.html)

P064 reported expression tiles, P073 and P114 used boxplots and P129 released coordinate and quartile data for performance plots. P010’s two-dimensional density contours require `render-original --geom density2d`. Parameterized native plots cover the specified Cartesian layers; individual-paper data availability and attribution are recorded separately.

## Numerical and rendering checks

Across ggplot2 3.4.2 with R 4.3.2 and ggplot2 4.0.3 with R 4.6.2, 20 plots supplied 6,480 corresponding layer rows. All panel and group identifiers, 51,158 numerical and palette fields, and eight ordered outliers agreed within the declared tolerances. The largest absolute numerical difference divided by one plus the magnitude of the R value was 1.22 × 10⁻¹⁴. Rendered figures also passed 644 checks at source-defined mark and colour-ramp locations. The native theme provides its own fonts, grid and categorical palette. [Layer comparisons](NATIVE-COMPARISON.json) · [Rendering checks](NATIVE-RASTER.tsv)

## Warnings and recovery

Read `WARNINGS.md` for removed numeric values, censored data, dropped singleton density groups or an empty layer. `outliers.tsv` retains the layer row, outlier index and value. `panels.tsv` maps panel numbers to facet labels. Unavailable input files return **SKIP3**. Restore the named file. Unsupported options, malformed input, missing factor positions, domain problems and conflicting aesthetic mappings return **FAIL2**. Correct the reported input or use a supported original ggplot2 operation. Write each attempt to a fresh destination. [Package and entry-point checks](BUILD.json)
