# Matplotlib in the 250-paper catalog

Thirteen papers in the December 15 edition have 31 Matplotlib observations covering QTL discovery curves, forest and QQ plots, genomic intervals, cluster agreement heatmaps, biomarker importance and spatial gene-expression profiles. [Current 13-paper review](PUBLIC-STUDY-USES.md) · [Seven-version comparison](PUBLIC-QUALIFICATION.md)

| Command after `java -jar omicsmatic.jar matplotlib` | Input and output |
| --- | --- |
| `qtl-discovery` | Reads gene-level P values or many association rows per gene from a TSV or gzip file. Writes a threshold table and an SVG showing the fraction of genes discovered. [Example and treatment of incomplete releases](P157.md) |
| `spatial-concordance` | Draws a signed bar per gene and marks supplied adjusted P values. Supports the interaction-only published panel and the three tracks in the authors’ notebook. [Command and thymus comparison](NATIVE.md) |
| `cluster-agreement` | Computes adjusted Rand indices for every pair of supplied cluster assignments in Java. Keeps negative scores. [Lung-tumor validation](PUBLIC-STUDY-USES.md#r008--lung-tumor-cell-typing) |
| `render-original` | Invokes the chosen Python Matplotlib runtime on typed input to draw lines, scatter points, grouped or stacked bars, intervals, annotated scatterplots and heatmaps. Exports SVG, PNG or PDF and an artist-coordinate table. [Options, installation and tested editions](ORIGINAL.md) |

The native commands run on Java. Use `matplotlib --help` for syntax and a new output directory for each analysis. For an original-renderer run, supply the Python executable and requested package edition. If that runtime is unavailable the command produces a skip with the recovery action. Invalid input or an upstream plotting failure is reported as an error. Review the run status and warning files before consuming results.

The study comparisons cover blood cis-pQTL discovery, spatial gene-expression concordance in human thymus, three UK Biobank biomarker panels and the fetal-kidney endothelial volcano plot. Coordinates, published figure comparisons, and limits of the public inputs are documented separately. [Blood pQTL](P157.md) · [Thymus](NATIVE.md) · [Biomarker and kidney figures](STUDIES.md)
