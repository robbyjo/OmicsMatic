# Matplotlib public package qualification

The original renderer accepts labeled matrix heatmaps and scatter plots with text at data coordinates. Both operations use the installed Matplotlib release specified by the caller. Each figure comes with its artist table and a runtime receipt that records the package version, final axis bounds and SHA-256 digests of the graphic and table. [QuadMesh API](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.pcolormesh.html) · [Text coordinates](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.axes.Axes.text.html)

## Matrix heatmaps

Supply one TSV row per x/y pair, with nonblank category labels and a finite numeric value. The axes retain the first observed category order. The first y category is at the top by default. `--invert-y true` moves it to the bottom, as in the R008 comparison. The `artists.tsv` file gives the row labels, center coordinates, scalar value and RGBA color read from the drawn QuadMesh.

```shell
java -jar omicsmatic.jar matplotlib render-original --kind heatmap \
  --input adjusted-rand.tsv --x column_k --y row_k --value adjusted_rand \
  --cmap coolwarm --vmin 0 --vmax 1 --square true --colorbar true --invert-y true \
  --expected-version 3.8.0 --python /path/to/python --format svg --out rand-heatmap
```

The `--vmin` and `--vmax` options set color limits. Omitting the limits uses the selected edition’s normalization. `--square true` gives equal axis scaling. `--colorbar false` omits the color scale. The runtime receipt records the effective limits after drawing, including the limits Matplotlib chooses for a constant matrix. [Original normalization](https://matplotlib.org/3.8.0/api/_as_gen/matplotlib.colors.Normalize.html)

## Annotated scatter plots

Use `--label COLUMN` to draw nonblank strings. By default the text position is the plotted x/y point. To replay positions calculated by a separate layout tool, supply both `--label-x COLUMN` and `--label-y COLUMN` in data coordinates. The appended `label`, `label_x` and `label_y` fields record the resulting Matplotlib text and positions. Unlabeled rows keep those three fields empty. Explicit numeric axis limits use the paired `--xmin`/`--xmax` or `--ymin`/`--ymax` options.

```shell
java -jar omicsmatic.jar matplotlib render-original --kind scatter \
  --input variance.tsv --x cell_count --y variance --label cell_type \
  --ymin 0 --ymax 0.22 --expected-version 3.6.3 --python /path/to/python \
  --format pdf --out variance-scatter
```

For an R046-style panel, populate the label column only on the rows selected by the authors, and set the upper y bound from the specific table. The authors used initial data-coordinate labels, then the separate adjustText package to reposition them. [Released PanGI notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/3_healthy_analysis/1_Atlas_breakdown_and_variance_analysis/02a_Variance_calculations_level_1_annot_allages.ipynb#L1455-L1465)

## Independent comparisons

The control tables use 64 measured NCI60 human cell-line profiles. Scatter plots use the first two expression features. Heatmaps use the means of 24 features for breast, CNS and renal cell lines. Matrix checks cover bounded and automatic color limits, rectangular and one-cell data, tick orientation, colorbar visibility and raster or vector export. Scatter checks cover labels selected on five of 64 rows. Each final JAR passed 35 independent original-renderer comparisons covering 1,911 data rows. The checks included five cases per release. All axis limits, artists and figure bytes agreed with the direct control for the same release. Seven previously validated ordinary scatter, line, bar, error-bar and interval plots in Matplotlib 3.8.0 also retained their original figure and artist-table bytes. [Complete comparison results](PUBLIC-QUALIFICATION.json)

Six editions were reported in the catalog, 3.3.4, 3.5.1, 3.6.3, 3.8.0, 3.8.4 and 3.9.2. Matplotlib 3.9.4 provided an additional release comparison. The paper-source guide distinguishes versions reported by authors from editions selected for comparison. [NCI60 study](https://doi.org/10.1038/73432) · [Paper evidence](README.md)

The R008 controls address two separate questions. On the image saved in the authors’ notebook, both packages reproduced all 361 interior RGB values and both sets of labels, including 63 distinct colors. The numeric values inferred from those colors span bins 1/256 wide. On a complete public region with 6,373 cells, the Java `cluster-agreement` command and an independent integer contingency-table calculation matched scikit-learn on all 361 comparisons between 19 PhenoGraph clusterings. Their adjusted Rand scores ranged from 0.3704319074362036 to 1.0. The full-precision heatmap produced the same SVG bytes as direct Matplotlib 3.8.0. The study did not state a Matplotlib edition for this panel. The authors’ published heatmap combined three arrays, so the single-region matrix addresses computational reproduction on a released region. [R008 comparison results](PUBLIC-QUALIFICATION.json)

The independent checker invokes Matplotlib directly, reads its artists, and compares them with the packaged command, including output bytes for a given Matplotlib release. Run it from that release’s Python environment. Each output directory must be new. [Portable verification program](../../../tools/literature/matplotlib_public_check.py)

```shell
python tools/literature/matplotlib_public_check.py heatmap --input adjusted-rand.tsv \
  --x column_k --y row_k --value adjusted_rand --cmap coolwarm --vmin 0 --vmax 1 \
  --square true --invert-y true --expected-version 3.8.0 \
  --format png --jar omicsmatic.jar --out direct-and-packaged
```

A missing Python runtime or a mismatch with `--expected-version` produces a skipped analysis. Select the matching interpreter and retry in a new output directory. A duplicate, missing or nonfinite matrix cell fails validation. Correct the labeled matrix before rerunning. Both statuses include `WARNINGS.md` and `analysis-status.json`.
