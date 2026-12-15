# Matplotlib figures and their data

OmicsMatic provides native Java commands for QTL discovery curves, spatial expression concordance and agreement between cluster assignments. `matplotlib render-original` draws a figure with an installed Python Matplotlib release and exports the data coordinates of the actual artists.

## Compare cell-type assignments

Give `cluster-agreement` a tab-delimited table with one row per cell, a unique cell ID and one cluster-label column per partition. Header order sets the axis order. By default the first column identifies cells. Use `--id COLUMN` to select another. Every observation needs a label in every partition.

```sh
java -jar omicsmatic.jar matplotlib cluster-agreement --input partitions.tsv.gz --id cell_id --out ari
java -jar omicsmatic.jar matplotlib render-original --input ari/agreement.tsv --kind heatmap --x x --y y --value value --cmap coolwarm --vmin 0 --vmax 1 --square true --invert-y true --colorbar true --xlabel k1 --ylabel k2 --title "Adjusted Rand Score" --python /path/to/python --out ari-figure
```

The index compares whether pairs of cells fall in the same cluster across two partitions, correcting for agreement expected by chance. Relabeling clusters preserves the score. Values below zero indicate less agreement than expected. For fewer than two cells, the index is one by convention and OmicsMatic records a warning. The R008 lung cancer notebook compares 19 neighborhood sizes from 10 through 100, in steps of five, and displays the scores with a color range of 0–1. The command retains negative scores in both the numerical agreement table and the heatmap artist table, even when the chosen color limits clip their displayed colors. [R008 author notebook](https://github.com/tznaung/NSCLC_SpatialOmics/blob/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts/PCF_Celltyping.ipynb#L953-L978)

The authors’ executed notebook preserves the colors of all 361 cells in the original heatmap. Its community-assignment vectors are unavailable in the public notebook. A separate calculation on 6,373 publicly released cells from lung tissue core 1A provides 361 full-precision numerical comparisons and a direct scikit-learn reference. [Region data](https://doi.org/10.5281/zenodo.10258578) · [Study audit and tables](literature/matplotlib/PUBLIC-STUDY-USES.md#r008--lung-tumor-cell-typing)

For other heatmaps, supply one finite `--value` per unique x–y label pair in long TSV format. Supply the complete rectangular grid. Categories follow first appearance. Rows start at the top by default and `--invert-y true` places the first row at the bottom. Artist coordinates are the cell centers, beginning at 0.5 on each axis. The renderer supports named Matplotlib colormaps, optional color limits, square cells and an optional colorbar.

## Render a figure with the original library

```sh
java -jar omicsmatic.jar matplotlib render-original --input variance.tsv --kind scatter --x samples --y explained --label cell_type_label --ymin 0 --ymax 0.55 --format pdf --python /path/to/python --expected-version 3.8.0 --out variance-figure
java -jar omicsmatic.jar matplotlib render-original --input tissue.tsv --kind errorbar --x estimate --y tissue --y-type category --error-axis x --lower ci_low --upper ci_high --out forest-figure
```

The variance example uses an illustrative y-axis maximum and Python release. The R046 author notebook sets the upper bound to 1.1 times the observed maximum. Leave labels blank on unannotated rows. By default each label starts at its data point. Supply both `--label-x` and `--label-y` to use recorded text positions in data units. The notebook also uses adjustText for automatic text placement. [R046 author notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/3_healthy_analysis/1_Atlas_breakdown_and_variance_analysis/02a_Variance_calculations_level_1_annot_allages.ipynb#L1455-L1465)

The renderer supports scatter points, lines, grouped or stacked bars, horizontal intervals, asymmetric error bars and labeled rectangular heatmaps. Bounds for error bars are absolute values. `--series` assigns groups for non-matrix plots. Use `--format svg`, `pdf` or `png`. The output includes the figure, an `artists.tsv` row for each input row, and `runtime.json` with the actual library versions, axis limits, settings and figure and artist-table checksums. [Matplotlib axes API](https://matplotlib.org/stable/api/axes_api.html)

## Draw a QTL or spatial-expression figure in Java

```sh
java -jar omicsmatic.jar matplotlib qtl-discovery --input associations.tsv.gz --gene gene_id --p pval_nominal --out discovery
java -jar omicsmatic.jar matplotlib spatial-concordance --summary thymus.tsv --markers all --out concordance
```

`qtl-discovery` computes the minimum association P value per feature and plots the fraction strictly below each threshold. When a release omits tested genes or weak associations, provide `--tested-count` and the known `--release-p-cutoff` to show the resulting bounds in `discovery.tsv` and `discovery.svg`.

`spatial-concordance` draws signed cosine values and markers from supplied adjusted P values. The summary fields are `gene`, `cosine`, `interaction_p_adj`, `bin_p_adj` and `age_p_adj`. To recompute profile cosines, add `--profiles FILE --group-a LABEL --group-b LABEL` with long-table columns `gene, sample, group, bin, expression`. The profile table documents centering and missing bins; the SVG, `bars.tsv` and `markers.tsv` identify what was drawn. [Human thymus Figure 3](https://www.nature.com/articles/s41586-024-07944-6/figures/3)

## Warnings and recovery

Choose a new output directory for each run. Exit **3** indicates a missing input or unavailable runtime. Restore the named local input or select a Python environment with compatible Matplotlib and NumPy. `--expected-version VERSION` checks the exact release. If installation is unavailable, the run records a skip. Exit **2** indicates invalid data, incompatible options or a failed analysis. Consult `WARNINGS.md` and `analysis-status.json`, correct the cause, and retry in a new output directory. [Matplotlib installation](https://matplotlib.org/stable/install/index.html)
