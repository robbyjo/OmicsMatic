# Cell atlas analyses

These commands implement specific operations from the [lymph-node study, P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) and [human gut atlas, R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/). Build the executable JAR from this revision. Use a new output directory for each analysis. All TSVs need headers. Keep individual-level data in approved storage.

**SKIP3** means an input, executable or required package is unavailable. Restore the file or install the indicated dependencies where permitted. **FAIL2** means validation or execution failed. Correct the reported issue and repeat in a fresh directory. Inspect `analysis-status.json`, `manifest.yaml`, `WARNINGS.md` when present and any `engine.log` before interpretation. A completed run may still carry warnings. Use trusted RDS and H5AD inputs.

| Study operation | Command | Starting material |
|---|---|---|
| P040 phenotype and graph summaries | [atlas-cells summarize](#marker-and-neighborhood-summaries) | Markers, cell metadata, directed neighborhood and expression, or a trusted single-cell R object |
| P040 density contrasts | [atlas-cells volcano](#volcano-plots) | Mean cell densities and raw test probabilities by location |
| R046 per-sample cell quality | [scautoqc classify and review](scautoqc.md) | Eight QC metrics and, for review, existing cell labels |
| R046 integration benchmarking | [scib benchmark](#batch-integration) | Preprocessed and integrated AnnData objects |
| R046 epithelial trajectory inputs | [atlas-cells trajectory](#trajectory-cohorts) | Epithelial cell metadata or a trusted single-cell R object |
| R046 pseudotime bins | [optbinning pseudotime](optbinning.md) | Healthy and disease pseudotimes |
| R046 deconvolution | [bayesprism deconvolve](bayesprism.md) | Single-cell and bulk count matrices plus cell type and state labels |
| R046 gene symbols | [atlas-cells symbols](#gene-symbols) | Differential-expression table and a human annotation database or exported mapping |

Use separate Python environments for SCTK and scIB. The verified SCTK workflow requires pandas 1.4.4 and Scanpy 1.9.1. The scIB comparison used pandas 1.5.3 and Scanpy 1.9.8. Installing both into one environment can change cluster decisions.

## Marker and neighborhood summaries

```sh
java -jar omicsmatic-0.4.1.jar atlas-cells summarize --cells cells.tsv --exprs exprs.tsv \
  --markers markers.tsv --hits hits.tsv --out lymph
```

The native Java route reproduces the [Figure 1 summaries](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L67-L137) for complete measurements.

* Supply `cell`, `celltype_level2`, `AreaShape_Area` in the metadata and `marker`, `marker_class` in the feature table.
* The expression table contains one row per cell with `cell` and a measurement column for every marker. Join by exact ID. Supply already transformed expression. The program does not infer a transformation or cofactor.
* The hit table has `from` and `to` cell IDs. As in S4Vectors `countLnodeHits`, each outgoing row counts, including duplicates and self-hits. A cell with no outgoing hits receives zero.
* `means.tsv` reports means of type markers per phenotype as in scuttle `aggregateAcrossCells`. `degree.tsv` records each cell. `spatial.tsv` reports mean area and mean outgoing degree, with all cells in the group denominator.

Alternatively replace the four TSV arguments with `--sce cells.rds --rscript /path/to/Rscript`. Supply a SingleCellExperiment with assay `exprs`, row field `marker_class`, the same cell metadata, unique names, and `colPair` named `neighborhood`. The bridge exports cell measurements in blocks. Provide adequate temporary disk space for the dense TSV. Install SingleCellExperiment, SummarizedExperiment and S4Vectors through Bioconductor.

## Volcano plots

```sh
java -jar omicsmatic-0.4.1.jar atlas-cells volcano --counts counts.tsv --rscript /path/to/Rscript --out plots
```

Supply one row per `Location` and `celltype`, the S3_DF and S3_R means of cells per square millimetre as `group1_counts` and `group2_counts`, and a positive raw `p` from the upstream location-specific tests. The [authors' code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L204-L293) subtracts the two log2 means after adding one to each density. At P < 0.05 the sign assigns DF or R. Zero change and P ≥ 0.05 give NS. Inspect `points.tsv` for all rows, including points above the study's vertical limit of 5.5. EnhancedVolcano, ggplot2 and ggrepel produce one PDF page per location in first-seen order. The axes use plain text to preserve the minus sign in viewers without a Symbol font. Label placement can depend on fonts and package versions.

## Trajectory cohorts

```sh
java -jar omicsmatic-0.4.1.jar atlas-cells trajectory --sce epithelial.rds --rscript /path/to/Rscript --out cohorts
```

The [epithelial trajectory script](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/megagutTrajectoryMonocle3.Rmd) uses column metadata. For native TSV input replace the R arguments with `--cells epithelial.tsv` containing `cell`, `study`, `organ_unified` and `disease`. `barcodes.tsv` retains input order for three groups. Ileal cases require pediatric_IBD or crohns_disease from Elmentaite2021, Martin2019 or Kong2023. Ileum and duodenum controls use all studies. Filter to epithelial cells upstream. Monocle trajectory inference and branch selection occur downstream.

## Gene symbols

```sh
java -jar omicsmatic-0.4.1.jar atlas-cells symbols --dge dge.tsv --rscript /path/to/Rscript --out symbols
```

Supply a `gene` column of Ensembl IDs and reserve `ensembl` for the original IDs. Install AnnotationDbi and org.Hs.eg.db through Bioconductor. The [study script](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/scripts/Rscript/run_dge_deseq2_per_celltype.R#L382-L401) takes the first returned symbol, and missing matches become `Unknown`. Exact key matching preserves version suffixes. Review the database versions, ambiguous keys and unmapped counts. `annotated.tsv` preserves the differential-expression rows and their order. To replay the table, replace `--rscript` with `--mapping symbols/mapping.tsv` using columns `ENSEMBL` and `SYMBOL`. Use an export covering all input keys.

## Batch integration

```sh
java -jar omicsmatic-0.4.1.jar scib benchmark --pre before.h5ad --post after.h5ad \
  --embedding X_scVI --python /path/to/venv/bin/python --out scores
```

R046 names [scIB 1.1.4](https://pypi.org/project/scib/1.1.4/). The [released notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/1_QC_and_integration/2_Integration_benchmarking/03_scIB_fullrun.ipynb#L2550-L2556) imports scib and invokes the distinct scib_metrics Benchmarker. Use `scib-metrics --help` for those separate operations. This command runs scIB 1.1.4 `metrics_fast`, with the study batch key and annotation field. The paper does not specify that exact preset.

Supply log-normalized expression with identical unique cell and feature indexes in order, matching nonmissing `donorID_unified` and `level_3_annot` metadata, a finite integrated representation and its sparse neighbor connectivity graph. Override metadata keys with `--batch` and `--label`. Confirm that the graph came from the supplied embedding. Compare the same cells across methods. `metrics.tsv` reports the label and batch silhouettes, batch PCR, isolated-label silhouette, graph connectivity and highly variable gene overlap. Review `versions.tsv` and diagnostic warnings, especially for small batches or feature panels. This subset excludes kBET, LISI and downstream rankings.

[Checks and reproducible synthetic examples](literature/omics-integration/README.md)
