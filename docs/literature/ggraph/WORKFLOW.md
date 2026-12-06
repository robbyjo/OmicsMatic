# Network plots with ggraph

OmicsMatic provides native Java layouts, sampled edge paths, colour scales and regulatory-network styling. The original R renderer produces PDF, PNG or SVG through ggraph 2.1.0. Build the current main checkout with `./gradlew executableJar` (Windows `.\gradlew.bat executableJar`). Run `java -jar build/cli/omicsmatic-0.4.1.jar ggraph --help` to list the commands. [ggraph 2.1.0 source](https://github.com/thomasp85/ggraph/tree/v2.1.0)

## Plot a graph

Supply a node TSV with a unique `name` column and an edge TSV with `from` and `to` columns containing those names. Each interaction is directed from the first endpoint to the second. Input order, repeated interactions and isolated vertices can affect the layout and figure.

```bash
JAR=/path/to/omicsmatic-0.4.1.jar
ggraph_cli() { java -jar "$JAR" ggraph "$@"; }

ggraph_cli render-original --nodes nodes.tsv --edges edges.tsv --style arc \
    --layout linear --format pdf --out network-pdf
```

Use `--style link` for straight links. Use `--layout fr --seed 42` for a repeatable force-directed layout or `--layout manual --coordinates coords.tsv` for measured positions. The coordinates TSV contains `name`, `x` and `y`. The original renderer writes the figure, layout, sampled edges, node points and label anchors. For repelled labels, the anchor coordinates are the input to device-dependent label placement. On dense graphs the original ggrepel solver also uses a wall-time limit. In the liver panel, repeated runs of either renderer at the same seed changed the painted text. With labels blanked, all 2,250,000 pixels matched. For a reproducible label comparison, retain the finished figure along with the font, device size and seed. `--rscript` selects the installed R executable, and `--r-library` adds a directory containing R packages. [Original runtime and checks](ORIGINAL.md)

## Work directly with coordinates and aesthetics

```bash
ggraph_cli layout --nodes nodes.tsv --edges edges.tsv --algorithm fr --seed 42 --out layout
ggraph_cli edge-paths --nodes layout/nodes.tsv --edges edges.tsv \
    --geometry link --points 100 --width-column importance --width-min 0.2 --width-max 1 --out paths
ggraph_cli gradient --table edges.tsv --column log2FoldChange --min -3 --max 1.5 \
    --low '#004488' --mid '#FFFFFF' --high '#994455' --out colours
```

Native `layout` writes `nodes.tsv` with coordinates. `--weights COLUMN` explicitly supplies attraction weights for the layout. Drawing importance as an edge width uses the separate `--width-column` option. For an arc plot use `--algorithm linear` and then `--geometry arc`. The paths output includes edge identifiers and explicit sample positions, and arc output includes Bézier control points. [Native algorithms and limits](NATIVE.md)

`gradient` appends `edge_colour` to the input table. Its default palette interpolates in CIELAB from dark blue through white to muted red, as in the T-cell study. Finite values outside supplied limits use the missing colour. The scale places the chosen midpoint at the centre of a symmetric interpolation range. With the example limits, 1.5 is inside the scale and maps to `#D0A0A6`. Omitting both limits trains the range on finite values. `--na-colour` controls the missing-colour token.

## Reproduce the study styles

**T-cell networks (P032).** Two Figure 3 panels and three Figure 4 panels arrange nodes on a line and draw directed arcs. Use `--style p032-fig3` or `--style p032-fig4`. Normalized edges use `colour_value` for signed fold change and `weight` for the width aesthetic. The released workbook already contains the transformed adjusted-P widths. Use those values directly when replaying the workbook. Figure 4 also uses the `linetype` column for the assay. Figure 3 uses the node `fill` column for the regulation category. The `--edge-*` and `--node-*` options select other column names. The original renderer records warnings about nonfinite widths. [P032 Methods](https://doi.org/10.1038/s41586-024-08314-y) · [Author figure scripts](https://doi.org/10.5281/zenodo.13924126)

**Liver regulatory network (P100).** `style-regulatory` accepts a scored interaction table (`TF,target,importance`) and a differential-expression table (`names,logfoldchanges,pvals_adj`). Use tab separators. `--regulators` accepts a single `name` column. Named column selectors allow other field names. By default the method keeps the 50 largest importance values per selected regulator, including ties at the cutoff. `--top all` preserves already selected interaction rows.

```bash
ggraph_cli style-regulatory --interactions scored.tsv --differential expression.tsv \
    --regulators selected.tsv --out styled
ggraph_cli render-original --nodes styled/nodes.tsv --edges styled/edges.tsv \
    --style p100-fig4d --seed 42 --format pdf --width 10 --height 10 --out liver-pdf
```

The source notebook gives regulator status precedence when a node is also a target. Among other targets it assigns colours at adjusted P ≤ 0.01 using a literal fold-change cutoff of **+0.1** in both directions. A target exactly at +0.1 keeps the default fill. Target size is rescaled from the absolute fold change of the coloured targets only. Labels use the separate absolute fold-change threshold of 0.6. Node order is the first occurrence of each regulator followed by the first occurrence of remaining targets. The paper omits its historical random seed. [P100 Methods](https://doi.org/10.1038/s41588-025-02407-8) · [Released notebook](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb)

## Warnings and recovery

- **Exit 3, skipped.** Restore the named input, or install the pinned R runtime and select it with `--rscript`. Native Java operations run directly from the JAR.
- **Exit 2, failed.** Read `WARNINGS.md` and any `runtime-error.txt` or `runtime.log`. Correct the reported identifier, table field, aesthetic or runtime error, then rerun into a new directory.
- **Completed with warnings.** Check missing widths or colours, dropped self-loops or coincident endpoints, and which seed produced the layout. P100’s published figure has 450 links and its released spreadsheet has 325 rows. The study comparisons treat the released network and the vector geometry as separate observations. [Paper comparisons](PAPERS.md)
