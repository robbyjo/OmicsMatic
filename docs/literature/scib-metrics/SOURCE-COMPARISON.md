# scib-metrics integration scores

The native commands reproduce selected CPU metrics from scib-metrics 0.3.3. They accept coordinates, metadata, sparse graphs, existing cluster assignments or a component-score table. To generate the full benchmark, use the original Python runtime on an annotated embedding file. ArchMap reports 0.5.0, which uses a different neighbour-graph interface. [0.3.3 release](https://pypi.org/project/scib-metrics/0.3.3/) · [0.5.0 release](https://pypi.org/project/scib-metrics/0.5.0/)

## Reproduce the numerical checks

From the project checkout, run the focused tests with the Gradle wrapper. They include singleton labels, coincident cells, directed graph components, label-partition agreement, explicit zero distances and high-distance float32 underflow.

```shell
./gradlew test --tests 'org.jlinalg.cli.ScibMetricsNative*Test'
```

The packaged commands below use a coordinate TSV whose first column is `cell`, and a metadata TSV containing `cell`, `cell_type` and `batch`. For LISI, supply a square Matrix Market distance graph and the cell IDs in its original row and column order.

```shell
java -jar omicsmatic.jar scib-metrics silhouettes --edition 0.3.3 --embedding coordinates.tsv --metadata metadata.tsv --label-col cell_type --batch-col batch --out silhouette-results
java -jar omicsmatic.jar scib-metrics lisi --edition 0.3.3 --cells cells.tsv --distances distances-90.mtx --metadata metadata.tsv --label-col cell_type --batch-col batch --out lisi-results
```

The default label silhouette score averages cell widths. The batch silhouette averages eligible cell types, and isolated labels use one-versus-rest groups. Graph connectivity uses the largest strongly connected component within each label. `agreement` evaluates an existing partition with normalized mutual information and the adjusted Rand index. The original workflow can estimate its own clusters. [Release source](https://pypi.org/project/scib-metrics/0.3.3/#files)

LISI checks the nonzero neighbour count, ranks stored distances and preserves explicit zeros. The float32 CPU exponential drops subnormal weights. These details can change an individual cell’s LISI even when the overall median is stable. Across nine synthetic graph fixtures, 2,838 individual scores agreed with the original within 0.000007. A separate high-distance regression checks cases where gradual underflow changes which weights survive. [Native LISI regression tests](../../../src/test/java/org/jlinalg/cli/ScibMetricsNativeLisiTest.java)

## Study scope

- The human neural organoid study reports 0.3.3. Its script compares twelve embeddings, enables Leiden agreement, disables k-means agreement and PCR, and exports scaled and unscaled results. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) · [Benchmark script](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/integration_evaluation/metrics_script.py#L51-L101)
- The gut atlas notebook compares four labelled coordinate matrices and displays scaled component scores and composite scores. It leaves the exact scib-metrics edition unspecified. The article’s separate scIB 1.1.4 citation identifies a different package. [Released analysis](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287)
- The popV lung and thymus notebooks compare five query embeddings grouped by donor and assay. Each saved figure contains a results table with min–max scaling disabled. The notebooks and environment specification leave the package edition unresolved. [Lung comparison](https://github.com/YosefLab/popv-reproducibility/blob/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/lung_models/figure_2/figure2_scib.ipynb) · [Thymus comparison](https://github.com/YosefLab/popv-reproducibility/blob/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/thymus_models/figure4/figure4_scib.ipynb)
- ArchMap reports 0.5.0 for query-to-reference analysis. Its atlas-upload script benchmarks five embeddings. The separate lung epoch notebook specifies reference/query batches and level-three cell labels. Its benchmark cells contain no execution record. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649598/) · [Atlas-upload script](https://github.com/theislab/archmap_data/blob/0bad86beb661d19fb0b635e26a4e2f54235bc9d9/mapping/archmap_reproducibility/benchmark_atlas_upload/benchmark_atlas_upload.py#L216-L237) · [Lung analysis](https://github.com/theislab/archmap_data/blob/0bad86beb661d19fb0b635e26a4e2f54235bc9d9/mapping/archmap_reproducibility/benchmark_number_epochs/hlca_benchmark.ipynb#L207-L215)
