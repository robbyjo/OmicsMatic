# scib-metrics for single-cell integration

Use `scib-metrics` to compare how well embeddings conserve cell identity and mix technical batches. The Java commands implement selected score calculations from release 0.3.3. The `original` command uses an installed copy of the Python distribution. The organoid atlas specifies 0.3.3. The intestinal atlas notebook imports the Benchmarker and leaves its Python package version unspecified. The separately reported scIB version 1.1.4 belongs to a different distribution. [Organoid atlas](https://doi.org/10.1038/s41586-024-08172-8) · [Intestinal atlas](https://doi.org/10.1038/s41586-024-07571-1) · [Release 0.3.3](https://pypi.org/project/scib-metrics/0.3.3/)

## Run a benchmark

```sh
java -jar omicsmatic.jar scib-metrics original --edition 0.3.3 --h5ad atlas.h5ad --batch-col donor --label-col cell_type --embeddings X_scvi,X_harmony --pre-embedding X_pca --python /path/to/python --out benchmark
java -jar omicsmatic.jar scib-metrics aggregate --edition 0.3.3 --table benchmark/scores-raw.tsv --scale true --out summary
```

The original worker supports editions 0.3.3 and 0.5.0. ArchMap reports using 0.5.0. For that edition use the standard profile and its own Python environment. Both editions write separate raw and min–max-scaled tables. [Runtime setup](scib-metrics-runtime.md) The R020 profile implements the organoid authors’ duplicate-cell and neighbour filtering, embedding keys and selected metrics. Use `--profile r020` with a study file containing those inputs. The input H5AD stays read-only. The standalone native graph and partition operations use supplied graphs and partitions. The original runtime also handles generating neighbours, clustering and kBET.

## Native operations

For instance, compare the same donors before and after integration from two coordinate tables and a keyed metadata file.

```sh
java -jar omicsmatic.jar scib-metrics pcr --edition 0.3.3 --pre unintegrated.tsv --post harmonized.tsv --metadata cells.tsv --batch-col donor --out pcr-result
```

Each native command needs `--edition 0.3.3 --out NEW_DIRECTORY`. For coordinates and metadata, use a tab-separated header with a unique `cell` identifier. Coordinate tables start with `cell` followed by numeric dimensions. A file ending in `.gz` may use gzip compression. The reader matches metadata and post-integration coordinates by cell ID. Metadata may contain additional unused cells. Pre and post coordinate tables must describe the same cells and may have different numbers of components. Supply observed labels and finite coordinates for all selected cells.

| Operation | Input options | Result |
|---|---|---|
| `silhouettes` | `--embedding coordinates.tsv --metadata cells.tsv --label-col type --batch-col donor` | Label silhouette, within-label batch silhouette, and the isolated-label score. `--metrics label,batch,isolated` selects results. Default isolation threshold is the minimum number of observed batches for any label. Exact Euclidean distances require quadratic time. |
| `connectivity` | `--cells cells.tsv --metadata cells.tsv --label-col type --distances knn15.mtx` | Mean across labels of the fraction of cells in each label’s largest strongly connected component on the directed graph. |
| `lisi` | `--cells cells.tsv --metadata cells.tsv --label-col type --batch-col donor --distances knn90.mtx` | Median cLISI and iLISI plus individual unscaled label and batch scores in `lisi.tsv`. The default effective perplexity is the integer part of the selected neighbour count divided by three. |
| `agreement` | `--metadata cells.tsv --label-col type --cluster-col partition` | Arithmetic-mean normalized mutual information and adjusted Rand index for a supplied clustering. |
| `pcr` | `--pre pre.tsv --post post.tsv --metadata cells.tsv --batch-col donor` | Batch-associated variance before and after integration and the scaled reduction. Use `--scale false` for post minus pre, `--n-components K` for a truncated PCA, or `--categorical false` for a numeric covariate. The default precision is float32. Select `--precision float64` when comparing to a double-precision JAX run. |
| `aggregate` | `--table scores-raw.tsv` or `--table scores-raw.csv` | Release-style component scores, class means and Total in `scores.tsv`. Both classes are required. |

Graphs use square Matrix Market coordinate matrices. The row and column order comes from `--cells`. Preserve edge direction and explicit zeros when exporting the upstream graph. LISI uses distances and the number of numerical nonzeros per nonempty row. Stored zero distances can participate in nearest-neighbour selection. Supply the original graph to compare the same neighbourhoods.

The aggregate input has one row per embedding and a final `Metric Type` row. Give each component a class of `Bio conservation` or `Batch correction`. The command discards existing columns marked `Aggregate score` and recomputes them. By default it min–max scales each metric across the supplied embeddings. A constant column becomes zero. Each class mean skips missing component scores, and Total weights the batch mean by 0.4 and the biological mean by 0.6. Use `--scale false` when scoring already normalized data or when the study explicitly used raw scores. Published rounded components limit the precision of any comparison.

## Warnings and recovery

A **SKIP3** result identifies a missing file, interpreter, dependency or required runtime edition. Check the named path and configure the Python runtime named in the diagnostic, then rerun to a new output directory. A **FAIL2** result identifies invalid inputs or a tool execution failure. Inspect the reported cause, original error and `WARNINGS.md`. A passing Java calculation cannot establish that a Python run succeeded. Keep the source package, runtime versions, input hashes, selected metric options and interpretation of rounded source data with each comparison.

[Validation and study coverage](literature/scib-metrics/QUALIFICATION.md)
