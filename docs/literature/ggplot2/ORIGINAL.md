# Original ggplot2 rendering

`ggplot2 render-original` fits the selected statistic in the installed R package, writes every built layer, and draws the same build to PNG or PDF. Its supported geometries are points, paths ordered by x (`line`), steps, count bars, supplied-height columns, tiles, boxplots, violins, one-dimensional densities, two-dimensional density contours and smooths. [ggplot2 build](https://ggplot2.tidyverse.org/reference/ggplot_build.html) · [Geometry reference](https://ggplot2.tidyverse.org/reference/)

## Install an original edition

Use an existing Rscript or install an isolated library with the project installer. The installer downloads the pinned CRAN source, validates its SHA-256, and resolves dependencies from the indicated dated snapshot. It requires an internet connection and a working R package build toolchain. A source compilation failure is visible in the R installation log. Use a fresh output directory for each retry. [CRAN archive](https://cran.r-project.org/src/contrib/Archive/ggplot2/) · [Installer](../../../tools/literature/ggplot2/install_original.py)

| Original R package | Exact qualification runtime | Dependency snapshot used by installer | CRAN source SHA-256 |
| --- | --- | --- | --- |
| 3.4.2 | R 4.3.2 | 2023-05-15 | `70230aa70a2c6f844fc41dd93e5f62af6859dfed390026ae58f223637e5283ca` |
| 4.0.3 | R 4.6.2 | 2026-05-01 | `690224bd61642b6222adb109470988e87f786e193cca77a15c0923cf9da73fa5` |

Each CRAN ggplot2 source release carries the MIT license and its accompanying notice. Existing installations can carry later dependencies. Inspect `runtime.tsv` and use `--require-version` to require a particular ggplot2 release. The May 2023 library was installed separately from current library paths. In the R 4.6.2 host environment, ggplot2 3.4.2 failed on a historical numeric-version check. Importing R 4.6.2 binaries into R 4.3.2 also produced an incompatible rlang symbol. Rebuild the private library using its intended Rscript. [Public P064 source-role audit](../temr/COMPANION-TOOLS.md)

```sh
# Optional pinned R 4.3.2 on Ubuntu 24.04 x86-64
python3 tools/literature/temr/install_original_r432.py --directory "$PWD/R-4.3.2"
python3 tools/literature/ggplot2/install_original.py \
  --rscript "$PWD/R-4.3.2/bin/Rscript" --release 3.4.2 --library "$PWD/ggplot2-342"

# Alternative with an existing compatible modern R
python3 tools/literature/ggplot2/install_original.py \
  --rscript /usr/bin/Rscript --release 4.0.3 --library "$PWD/ggplot2-403"
```

## Render and inspect a figure

For a single layer, supply a UTF-8 tab-separated table with unique column names. The aesthetic options take literal column names. R infers numeric columns from the data. Use `--x-type factor` to retain numeric-looking study categories and `--x-levels GROUP_A,GROUP_B` to preserve their display order. The same controls apply to y, colour and fill. Empty cells and the literal `NA` denote missing data.

```sh
java -jar omicsmatic.jar ggplot2 render-original \
  --input expression.tsv --geom boxplot --x tissue --x-type factor --y expression \
  --fill tissue --facet study --y-label 'Normalized expression' --format pdf \
  --rscript "$PWD/R-4.3.2/bin/Rscript" --library "$PWD/ggplot2-342" \
  --require-version 3.4.2 --out tissue-boxes
```

| Requested display | Options and interpretation |
| --- | --- |
| Scales and labels | `--x-transform` and `--y-transform` accept identity, log1p, log10, log2, sqrt and reverse. The original log1p keeps zero, maps −1 to −Inf and values below −1 to missing values with warnings. `--x-limits lo,hi` and `--y-limits lo,hi` set scale limits **before** statistics, which can change quartiles, densities and counts. `--x-label`, `--y-label` and `--title` set display text. |
| Secondary y axis | Set a finite positive `--secondary-y-factor K` for the original `sec_axis` transformation y ↦ K·y. Optional `--secondary-y-label TEXT` and increasing `--secondary-y-breaks 0,300,600,900,1200,1500` set the title and break values in secondary units. The primary y must be numeric. `secondary-axis.tsv` returns the drawn tick label, displayed secondary value, original primary y and scale-coordinate position for each panel. |
| Binned categories and frequencies | `bar` counts input rows by category and computes y from those counts. `col` uses supplied heights. Both accept `--position stack`, `fill` (relative height) and `identity`. |
| Heatmaps and palettes | Map `--fill COLUMN`; `--fill-low '#FFFFFF' --fill-high '#447241'` requests the upstream Lab gradient, and `--tile-border '#FFFFFF'` sets a constant border. For categorical scales, pair `--fill-levels` with `--fill-values`, or `--colour-levels` with `--colour-values`, in matching order. |
| Point ranges | Pair `--xmin` with `--xmax`, and/or `--ymin` with `--ymax`, on a single point layer. The output includes the original points followed by separate uncapped horizontal and vertical segments. Supply already calculated interval bounds. |
| Density and smooths | `density` computes y from a single numeric x. `density2d` uses the original MASS-backed density contours. `smooth` supports explicit `--smooth-method loess` or `lm` and the original automatic method when omitted. Group sizes, missing or nonfinite values, and degenerate fits are reflected in the upstream warnings. |
| Facets, export size | `--facet COLUMN` uses fixed-scale wrapped panels. `--facet-levels` specifies their order. `--width` and `--height` are pixel dimensions, and `--dpi` controls the PDF dimensions in inches. Defaults are 960 × 640 pixels at 96 dpi. |

For a shared coordinate system with multiple data sources, supply `--layers SPEC.tsv`. Its header is exactly `geom, input, x, y, colour, fill, group, position` with tabs as delimiters. Each row adds one layer in draw order. Relative input paths are resolved against the layer file. Use an empty cell for each unused mapping. This example draws cell-type proportions and overlays precomputed markers using the same x categories. Category levels, titles, facets and axes apply to the complete plot.

```sh
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  geom input x y colour fill group position \
  bar cells.tsv gene '' '' cell_type '' fill \
  point summary.tsv gene marker_y '' '' '' '' > layers.tsv
```

The source-figure audit distinguishes published figures, measured geometry and unassigned package use. This command accepts a fixed set of mapped geometries. More specialized author annotations, composite layouts, external extensions, nonlinear coordinates and base-map feature extraction retain their own attribution. [Audited 250-paper roles](../temr/COMPANION-TOOLS.md)

## Outputs and warnings

| File | Contents |
| --- | --- |
| `figure.png` or `figure.pdf` | Drawing of the actual built layers using R's graphics device. Font and graphics-device differences can affect pixel output. |
| `layer-1.tsv`, `layer-2.tsv`, … | Every returned column from the corresponding ggplot2 build data frame in its original row order. List values such as outliers are comma-separated. `layer.tsv` repeats the first layer for single-layer consumers. |
| `outliers.tsv` | One row per boxplot outlier, with one-based layer, layer-row and outlier indices. Multiple identical values remain separate observations. |
| `panels.tsv`, `scales.tsv` | Original facet layout and per-panel axis labels, requested transformations, ordered levels, requested limits, trained limits and expanded ranges. Trained numeric bounds use transformed scale units. |
| `layers.tsv`, `runtime.tsv`, `manifest.yaml` | Layer inputs, mapped columns, positions and statistic row counts, runtime versions and paths, exact input and output hashes. |
| `WARNINGS.md` | Missing aesthetic data, removed rows, empty statistics and R rendering conditions. Review it alongside `analysis-status.json` and `upstream-warnings.txt`. |

**SKIP3** means the input, Rscript, required library or requested package release was unavailable. Install or supply the indicated prerequisite and rerun in a new output directory. **FAIL2** means the mapping, data, scale settings or draw failed. Correct the reported cause and rerun. An unsuccessful command retains diagnostics without publishing a partial figure.

## Original scientific control

The public `survival::mgus2` reference contains baseline hematology measurements. We use its 1,384 released rows, including 13 with missing hemoglobin. Original R prepares the reference from the pinned CRAN archive and compares it with the installed source object when that edition is present. The paired controls compare built-table columns and rows, warning conditions, facets and the rendered images separately for each ggplot2 version. The study-specific figure replays use the source datasets for those papers. [Original reference](ORIGINAL-REFERENCE.json) · [R controls](../../../tools/literature/ggplot2/original_controls.R) · [Qualification runner](../../../tools/literature/ggplot2/original_qualification.py)

### Validation results

Fourteen plots exercised all eleven supported geometries, both smooth methods, a two-layer proportional bar plot, two point-range layers, a manual palette and a continuous Lab gradient. Independent R calls used the original geometry functions. For each run, the comparator matched all named fields in draw order and compared the PNG files byte for byte. [Independent comparator](../../../tools/literature/ggplot2/original_qualification.py)

| Host and graphics runtime | Plots | Matched fields in layers and panel layout | Byte-identical PNGs |
| --- | ---: | ---: | ---: |
| Linux, R 4.3.2, ggplot2 3.4.2 | 14 | 65,285 | 14 |
| Linux, R 4.6.2, ggplot2 4.0.3 | 14 | 69,625 | 14 |
| Windows, R 4.6.1, ggplot2 4.0.3 | 14 | 69,625 | 14 |

Both measured hemoglobin groups preserved the original median and interquartile limits. The 624 women with available measurements had a median of 13.0 and quartiles of 11.8 and 14.0. For 747 men the median was 14.1 and the quartiles were 12.6 and 15.3. Each group retained its original repeated outlier values. The 3.4.2 violin build emitted 1,024 rows. Version 4.0.3 emitted another six rows, one for each of the three quartiles in each sex group. In every environment, 29 of 31 original layer and panel tables were byte-identical. The two segment tables presented their named columns in different orders because the direct R calls inherited aesthetics and the bridge specified them explicitly. All their row-ordered endpoint and aesthetic values matched. [Linux 3.4.2 results](ORIGINAL-342.json) · [Linux 4.0.3 results](ORIGINAL-403.json) · [Windows 4.0.3 results](ORIGINAL-WINDOWS.json)

The release-specific installer restored 23 private packages for 3.4.2 and 17 for 4.0.3 on Linux. The Windows 4.0.3 run used a library built by the same installer. Three missing-runtime conditions returned SKIP3, four invalid inputs or limits returned FAIL2, and a PDF with missing clinical observations completed with a visible warning. All seven unsuccessful runs withheld partial outputs. [Verified installations](ORIGINAL-INSTALLATION.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json)

### Final package with log1p and secondary axes

The final JAR, SHA-256 `215623245df8cee6678af9f89aaf6bb50036148636467d0ae6270fd4487da8a9`, reran all fourteen controls and added two plots per environment. Each of the **48 PNGs** matched the independent original R drawing byte for byte. All **249,365 named fields** in the layer, panel and axis tables matched exactly: 80,185 on Linux with ggplot2 3.4.2, and 84,590 each on Linux and Windows with ggplot2 4.0.3. In each environment, 34 of 36 tables were byte-identical, with the same two interval-column order differences described above. [Linux 3.4.2](FINAL-ORIGINAL-342.json) · [Linux 4.0.3](FINAL-ORIGINAL-403.json) · [Windows 4.0.3](FINAL-ORIGINAL-WINDOWS.json)

A centered diagnosis-year control verified raw log1p on values below −1, at −1, at zero and above zero. All three runtimes preserved missing values, negative infinity, zero and the finite transformed coordinates, respectively. The proportion chart placed the secondary labels 0, 300, 600, 900, 1,200 and 1,500 at primary positions 0 through 1 in 0.2 increments, subject to upstream floating-point interpolation at the origin. All 12 final failure and warning controls passed, including rejection of duplicate breaks, a zero factor, a secondary label without a factor and a discrete primary y axis. [Final diagnostics](FINAL-ORIGINAL-DIAGNOSTICS.json)
