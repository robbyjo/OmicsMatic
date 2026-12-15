# CCPlotR cell–cell interaction plots

Use `ccplotr circos` to plot scored, directed ligand–receptor interactions. Arrows run from the sender’s ligand to the receiver’s receptor. A cell-color band identifies the cluster, and an expression band shows the gene’s mean expression in that cluster. The native command implements option C from CCPlotR 0.99.3. The `original` command runs the R package for options A, B and C. [Original package](https://github.com/Sarah145/CCPlotR/tree/b84f80262720cc1f0e0a6dea96791ff4384d2d45)

## Run with your data

Prepare two UTF-8 tab-separated files. An interaction table has `source`, `target`, `ligand`, `receptor` and numeric `score` columns. An expression table has `cell_type`, `gene` and numeric `mean_exp`. Match the cell and gene identifiers exactly. An optional colors file has `cell_type` and `color` columns and uses hex colors such as `#9467bd`. Use a new output directory for each run.

```sh
java -jar omicsmatic.jar ccplotr circos --interactions interactions.tsv --expression expression.tsv --top 15 --palette PuRd --cell-colors colors.tsv --out circos-result
```

The Java operation keeps ties at the score cutoff and scales arrow line widths from 1 to 5 over the selected scores. It writes `circos.svg`, `chords.tsv`, `sectors.tsv`, a run manifest and a status record. The chord table retains source row numbers, directions, scores and endpoint coordinates. The sector table includes the matched expression and color for each cell–gene combination. The SVG is a Java rendering. Use the R operation for circlize's original graphics.

## Use CellPhoneDB scores

The MASLD study’s Figure 6f script selects both directions between central vein endothelial cells and hepatic stellate cells, removes incomplete gene pairs and keeps positive scores. The Methods also report a P-value cutoff of 0.01. The released plotting code reads the interaction-score matrix directly. Supply an already filtered matrix if your analysis requires a significance threshold. [Study](https://doi.org/10.1038/s41588-025-02407-8) · [Analysis script](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/CPDB.R#L25-L40)

```sh
java -jar omicsmatic.jar ccplotr prepare --scores interaction_scores.tsv --sender Central_Vein_EC --receiver HSC --averages cluster_averages.tsv --out prepared
java -jar omicsmatic.jar ccplotr circos --interactions prepared/interactions.tsv --expression prepared/expression.tsv --top 15 --palette PuRd --cell-colors colors.tsv --out plot
```

The score file needs `gene_a`, `gene_b` and both `sender|receiver` column names. Supply precomputed Seurat cluster averages, with a `gene` column and one column per cluster, to generate `expression.tsv`. The preparation command preserves input row order, reshapes each pair in both directions and applies the authors’ label substitutions. Omit `--averages` if you already have long-format expression. The study used `#9467bd` for HSC and `#E2E8A7` for Central_Vein_EC.

## Run the original R package

```sh
java -jar omicsmatic.jar ccplotr original --option C --interactions interactions.tsv --expression expression.tsv --palette PuRd --top 15 --library /path/to/R-library --out upstream-result
```

Use `ccplotr original --help` for Rscript selection and plotting options. Install the [pinned CCPlotR package](https://github.com/Sarah145/CCPlotR/tree/b84f80262720cc1f0e0a6dea96791ff4384d2d45) and its dependencies in the configured R library. The native operations run directly in Java.

**Warnings and recovery.** Exit 3 means a prerequisite was unavailable. Read `WARNINGS.md`, restore the named input or runtime, and retry with a new output directory. Exit 2 identifies an input, option or runtime error. Check the cited file, column or package. A native plot with missing expression rows has transparent bands for those sectors and reports the number of missing matches. Duplicate matched expression keys and undefined expression color scales produce a failure. Read `analysis-status.json` and any warnings before using a plot.

This product includes color specifications and designs developed by Cynthia Brewer (http://colorbrewer.org/). The sequential color tables are derived from RColorBrewer 1.1-3, and the bundled notice accompanies the palette data. [RColorBrewer](https://cran.r-project.org/package=RColorBrewer)
