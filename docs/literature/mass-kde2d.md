# Two-dimensional density with MASS bandwidths

Use `mass-kde2d` for a Gaussian density grid or for two groupwise displays described in [P051, Architecture of the neutrophil compartment](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/). Java computes the density and draws the plots locally. The command accepts an existing pair of coordinates. It does not compute an embedding or infer group membership.

**For P051, choose how to assign density to each point.** The authors give the grid size and percentiles. The paper leaves the grid lookup unspecified. Compare `nearest` and `bilinear` with the same coordinates before using either display. A point hidden for display still belongs to its original group. Do not use this selection as a sample exclusion list.

## Run

Provide a tab-separated file with a header. Choose two finite numeric columns and, for profiles, a group column. Choose a unique ID column if available. Otherwise IDs are one-based input record numbers. Repeated coordinates retain their full weight. Each command needs a new output directory.

```sh
java -jar omicsmatic.jar mass-kde2d --input map.tsv --x UMAP1 --y UMAP2 --n 80,120 --plot true --out surface
java -jar omicsmatic.jar mass-kde2d --input map.tsv --x UMAP1 --y UMAP2 --group hub --id cell --profile display --assign nearest --plot true --out display
java -jar omicsmatic.jar mass-kde2d --input map.tsv --x UMAP1 --y UMAP2 --group hub --id cell --profile core --assign bilinear --plot true --out core
```

| Mode | Within each group | Output |
| --- | --- | --- |
| Grid, the default | Use 25 points per axis by default. Omit `--group` for a single surface. | `grid.tsv` and `summary.tsv` |
| `--profile display` | Retain points at or above the 15th percentile. The inclusive tie convention is an implementation choice. | Also `points.tsv` with all points in input order |
| `--profile core` | Retain points strictly above the 80th percentile. Ties at the cutoff are excluded. | Also `points.tsv` with all points in input order |

Profiles fix the grid at 100 by 100 with automatic bandwidths and group-specific ranges. Nearest selects the closest grid coordinate on each axis, choosing the lower coordinate for equal distances. Bilinear interpolates first along x and then along y. Each cutoff uses the R type 7 quantile of the **point densities** in that group. The selected fraction can differ from 85% or 20%, particularly when many observations coincide.

Read `grid.tsv` with the one-based x index varying fastest. `summary.tsv` includes the sample count, grid size, bandwidths, kernel standard deviations, grid endpoints and any selection cutoff and count. With `--plot true`, find each group's self-contained SVG in `plots.tsv`. Colors use the individual grid's peak. Compare the numerical legends when viewing different groups.

## Bandwidths and limits

[The MASS convention](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/kde2d.html) uses a product of two normal densities. Each kernel standard deviation equals one quarter of its reported bandwidth. For N observations the automatic bandwidth on each axis is

```text
h = 4 × 1.06 × min(sample standard deviation, interquartile range / 1.34) × N^(-1/5)
```

Grid mode accepts one or two comma-separated values for `--n` and `--h`. For example, `--h 4,8` sets kernel standard deviations to 1 and 2. The default limits are the observed ranges. Override them with `--lims -3,4,-3,5` in xmin,xmax,ymin,ymax order. Limits change evaluation coordinates only. The density integrates over the whole plane, so the grid need not contain all probability mass. The Java API is [MassKde2d](../../src/main/java/org/jlinalg/stats/MassKde2d.java).

**If analysis stops**, check standard error and `WARNINGS.md` in the new output directory when present. Exit 3 means the input is unavailable. Restore it and retry with a fresh directory. Exit 2 signals invalid input, options or output. Check named columns, finite values, unique IDs and group sizes. Automatic smoothing needs positive spread and IQR on both axes. For a constant axis, grid mode requires a justified positive bandwidth and explicit increasing limits. Do not invent values to make a profile run. The grid limit is 16,384 points per axis and four million values in total. Plotting needs at least two points per axis.

## What the comparison establishes

[The numerical record](mass-kde2d/RESULTS.json) checks the first two measurement blocks of the paper's Extended Data Fig. 6j workbook. CD14 and PD-L1 occupy B/C and I/J. The blocks supply 4,027 and 37,462 pairs. Here `hub` labels the source block. These measurements test the software independently of the UMAP maps. Reproducing the maps would require the original embedding coordinates, hub assignments and lookup convention.

| Rule | Group | Nearest selected | Bilinear selected | Points whose selection changed |
| --- | --- | ---: | ---: | ---: |
| Display | naïve | 3,424 | 3,424 | 52 |
| Display | flu intravascular | 33,093 | 31,842 | 3,455 |
| Core | naïve | 793 | 805 | 192 |
| Core | flu intravascular | 7,322 | 7,492 | 3,874 |

Equal counts can conceal different selections. For example, the two naïve display runs exchange 26 points in each direction. For each lookup choice, all Java selections agreed with both R controls. The largest absolute density difference was below 9 × 10⁻²². This agreement applies to these inputs and choices.

## Repeat the software check

Run from the repository root. Supply the [CRAN MASS 7.3-61 archive](https://cran.r-project.org/src/contrib/Archive/MASS/MASS_7.3-61.tar.gz) in the working directory. The article writes the version as 7.3.61. The R script verifies the archive, loads its density and bandwidth routines in an isolated environment and also calls installed MASS. Other functions use the current R installation. The recorded run used R 4.6.1 and installed MASS 7.3-65.

```sh
python -B tools/literature/mass-kde2d/study.py source.xlsx study.tsv --fetch
Rscript --vanilla tools/literature/mass-kde2d/reference.R study.tsv reference MASS_7.3-61.tar.gz
python -B tools/literature/mass-kde2d/compare.py omicsmatic.jar study.tsv reference checked
```

Omit `--fetch` to use an existing unmodified workbook. [study.py](../../tools/literature/mass-kde2d/study.py) checks the source checksum and column headings. Read [reference.R](../../tools/literature/mass-kde2d/reference.R) and [compare.py](../../tools/literature/mass-kde2d/compare.py) for the independent controls, numerical tolerances, plot checks and failure cases. If downloads, Python, R with `tools::sha256sum` or MASS are unavailable, skip this optional comparison. The Java analysis itself requires none of these dependencies.
