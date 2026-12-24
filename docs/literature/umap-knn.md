# UMAP from ranked neighbors

Use `cell-embed --method umap --engine java` to visualize jointly measured cells when the nearest neighbors are already known. The command takes ranked distances from [weighted nearest neighbors](seurat-groups/wnn.md), including asymmetric distances. It skips the distance search. The fit runs in Java without R or Python.

**Choose the convention before fitting.** Both modes read the same table of k neighbors per cell, excluding the cell itself. They estimate different bandwidths and can yield different maps.

| `--knn-mode` | When to use it | Bandwidth calculation |
| --- | --- | --- |
| `uwot` | A Seurat weighted neighbor list passed directly to uwot | Keep all k columns. Omit rank 1 only when fitting the bandwidth to log₂(k). Keep that distance for the local offset and the edge weight. |
| `umap-learn` | A neighborhood that needs a zero-distance self column in front of the k neighbors | Count the implicit self slot. Fit the bandwidth using all k supplied neighbors with target log₂(k + 1). |

The first mode follows [Seurat 5.6.0](https://github.com/satijalab/seurat/blob/v5.6.0/R/dimensional_reduction.R) and the list input in [uwot 0.2.5](https://cran.r-project.org/package=uwot). The second uses the graph conventions of [umap-learn 0.5.3](https://pypi.org/project/umap-learn/0.5.3/). Both use the existing [Java UMAP optimizer](umap-native.md). Choose the initialization, seed, spread, minimum distance and number of epochs for your own analysis.

## Run a small example

Use the two seven-cell tables in the [WNN guide](seurat-groups/wnn.md#try-seven-cells) and choose fresh output directories.

```sh
java -jar omicsmatic.jar seurat-groups wnn --first first.tsv --second second.tsv --k 3 --range 5 --out joint
java -jar omicsmatic.jar cell-embed --method umap --engine java --knn joint/neighbors.tsv --knn-mode uwot --min-dist 0.3 --seed 42 --out joint-map
java -jar omicsmatic.jar cell-embed --method umap --engine java --knn joint/neighbors.tsv --knn-mode umap-learn --min-dist 0.3 --seed 42 --out alternate
```

Each map has seven rows in `results.tsv`. Compare `bandwidths.tsv` and `graph.tsv` before comparing coordinates. Each edge in the exported graph occurs once. Use `--nodes joint-map/nodes.tsv --graph joint-map/graph.tsv` with the same layout settings to replay the Java fit. The manifest records the input digest, calibration mode, supplied k, effective neighbor count and smoothing parameters.

## Prepare the input

Use an unquoted tab-separated file, optionally gzipped. Keep the exact header and column order below.

```tsv
cell	rank	neighbor	distance
```

- Put all rows for one cell together. Number its neighbors consecutively from 1 to k in nondecreasing distance order. Use the same k for all cells, at least two and less than the number of cells. The group order defines the output order.
- Use each target ID at most once per cell. Every target must also occur as a query. Exclude self. Distinct cells may have zero distance or tied distances. Keep exact cell labels, including leading zeros.
- Use nonnegative finite distances in float32 range. The two directions may differ or one may be absent. Do not supply rank alone, similarities, or the `wknn.tsv` and `wsnn.tsv` adjacency tables.
- Omit `--matrix`, `--metric`, `--neighbors`, `--nodes` and `--graph` when using `--knn`. The limits are 100,000 cells and 10 million supplied rows. Smoothing uses `--local-connectivity 1` and `--set-op-mix-ratio 1` by default. A mix of zero keeps mutual edges only.

**Warnings and required actions.** Exit 3 means a required input is missing. Restore it and use a new output directory. For exit 2 correct the reported table or option error. Both withhold coordinates. For uwot, a warning after 64 unsuccessful bandwidth iterations reports how many cells used the best bandwidth found. Check ties, distance scaling and local connectivity. Check graph connectivity if cells have missing coordinates. Keep the source reductions, ranks and per-cell outputs private.

## Link to the catalog

The [24 December catalog](catalog-20261224/tool-uses.tsv) records 48 UMAP uses across 47 papers. Three examples motivate this interface.

| Study | What the authors visualized |
| --- | --- |
| [P082](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/) | Leukemia CITE-seq cells with a weighted combination of RNA and protein measurements. |
| [P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) | Liver cell profiles using 50 gene expression components and 49 chromatin accessibility components after excluding the first LSI dimension. |
| [R025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578893/) | A joint RNA and antibody neighborhood graph for paediatric CITE-seq data. |

A paper's use of weighted neighbors does not establish its exact runtime, options or input graph. Recreating the published figures would also require matching the cells, reductions, neighbor searches, optimizer and random state.

## Check against the original software

The [numerical report](umap-knn/RESULTS.json) separates three generated examples from the 512-cell [liver study subset](seurat-groups/wnn.md#recheck-the-public-liver-study). We ran [Seurat](../../tools/literature/seurat-wnn/reference.R) for both neighbor searches in each modality, supplied those ranks to Java WNN and compared its joint ranks and distances with Seurat. For each convention we then gave the **same Java WNN distances** to the upstream graph builder and Java. That isolates the bandwidth and fuzzy graph calculation from small differences in the preceding WNN distances.

| Input | Cells | Seurat ranks matched | Edges per mode | Largest uwot weight error | Largest umap-learn weight error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synthetic RNA and protein | 272 | 5,440 | 3,293 | 1.11e-07 | 1.22e-06 |
| Synthetic RNA and accessibility | 300 | 6,000 | 3,508 | 1.08e-07 | 8.34e-07 |
| Synthetic unnormalized inputs | 90 | 720 | 490 | 9.14e-08 | 0 |
| P187 liver subset | 512 | 10,240 | 6,650 | 1.05e-07 | 1.07e-06 |

All eight edge sets matched their respective references. All eight replays reproduced the Java coordinates byte for byte. The unnormalized example uses a local connectivity of 0.65 and a set operation mix of 0.4. The others use 1 for both.

Java uses double precision in the uwot bandwidth search and float32 for membership weights and fuzzy set operations. The comparison permits absolute differences up to 2 × 10⁻⁷ for uwot and 3 × 10⁻⁵ for umap-learn. Membership weights that round to zero in float32 are omitted. Each graph was checked before epoch pruning. Every Java replay used a random initialization, seed 42 and 100 epochs. Recalculation on a subset changes the available neighbors. These checks cover graph construction and Java replay only. The published full-cohort coordinates and biological conclusions remain outside this comparison.

### Repeat the checks

Use Java 21, R 4.6.1 with Seurat 5.6.0 and uwot 0.2.5, and a separate Python 3.11 environment for the [comparison](../../tools/literature/umap_native/check_knn.py). The [R comparison](../../tools/literature/umap_native/uwot_knn.R) uses uwot's list functions and records bandwidth search failures. Use fresh output paths.

```sh
python -m pip install umap-learn==0.5.3 numpy==1.26.4 scipy==1.11.4 scikit-learn==1.3.2 numba==0.59.1 pynndescent==0.5.13 setuptools==75.8.0
Rscript --vanilla tools/literature/seurat-wnn/reference.R synthetic
python tools/literature/umap_native/check_knn.py --java JAVA --jar JAR --rscript RSCRIPT --reference synthetic --report synthetic.json
```

For the additional P187 comparison, first follow the [checksum and reduction extraction instructions](seurat-groups/wnn.md#recheck-the-public-liver-study) on the public GEO deposit. Confirm the two reduction names and file hashes in the report. Store working files privately.

```sh
Rscript --vanilla tools/literature/seurat-wnn/reference.R controls reductions/reduction-3.tsv reductions/reduction-7.tsv
python tools/literature/umap_native/check_knn.py --java JAVA --jar JAR --rscript RSCRIPT --reference controls --liver --report comparison.json
```
