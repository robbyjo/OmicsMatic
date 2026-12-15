# scib-metrics 0.3.3 qualification

The Java commands calculate scores on supplied embeddings, directed graphs and partitions. The original adapter executes the released Python Benchmarker.

## Numerical comparisons

Nine control datasets included 11-, 43-, 96- and 259-cell random samples, coincident coordinates, singleton types and unequal group sizes. Graph connectivity and adjusted Rand indices agreed exactly. Arithmetic normalized mutual information differed by at most 2.23 × 10⁻¹⁶. The largest absolute difference across finite label, batch and isolated silhouette results was 3.40 × 10⁻⁸. The original batch silhouette raised an exception in 18 controls with no eligible label. The CLI reports the cause and allows other silhouettes to be selected.

The per-cell LISI comparison covered 2,838 values with maximum absolute difference 6.92 × 10⁻⁶. Median-based scores differed by at most 2.39 × 10⁻⁷ across finite comparisons. Undefined and infinite reference values were preserved. Tests used scib-metrics 0.3.3, pandas 1.5.3, SciPy 1.10.1, scikit-learn 1.2.2, NumPy 1.24.4 and JAX 0.4.23. [Released distribution](https://pypi.org/project/scib-metrics/0.3.3/)

Use compatible CPU builds of JAX and jaxlib for original categorical PCR. The release’s one-hot encoder raises an error on JAX 0.4.23 when it passes a scalar class count as a static argument. Unmodified JAX and jaxlib 0.4.7 execute that calculation. An exactly zero pre-integration contribution causes a division-by-zero error in the scaled comparison. Select the signed difference with `--scale false` when that is the intended analysis.

The PCR comparison covered 28 controls including truncated and full PCA, scaled and signed results, reversed embeddings, constant input, one batch, and a near-zero baseline. All finite pre, post and comparison values matched the original CPU implementation within 6.64 × 10⁻⁸. A separate exactly zero baseline produced the upstream division error and the Java FAIL2 diagnostic. Across 64 values from four score-table runs, the native raw and min–max aggregates matched exactly. These controls include missing scores, constant columns and a single embedding. [Regenerate reference scores](make_score_oracle.py) · [Compare the CLI](compare_scores.py)

The full packaged Python adapter was also compared with a direct Benchmarker invocation for standard 0.3.3, standard 0.5.0 and the R020 profile. All returned score tables, including class and total aggregates, agreed exactly on the synthetic fixture. The seeded R020 comparison retained 382 of 384 cells. For historical unseeded Leiden runs, independent graph partitions can change NMI, ARI and their aggregates. Use the optional Leiden seed when a reproducible new comparison is required. [Original benchmark controls](ORIGINAL.md)

## Paper coverage

| Paper | Source evidence |
|---|---|
| Organoid atlas (R020) | The article specifies scib-metrics 0.3.3. Extended Data Fig. 1b gives nine components and three aggregates for all twelve embeddings to two decimals. Recalculation from printed components differs by at most 0.006. The public H5AD contains the twelve embeddings and study metadata. [Article](https://doi.org/10.1038/s41586-024-08172-8) |
| Intestinal atlas (R046) | A notebook used donor and cell type for four coordinate matrices. It imports scib_metrics and omits its version. The article’s scIB 1.1.4 refers to another distribution. The tables contain 40 normalized components and 12 aggregates. Recalculation from stored components agrees within 4 × 10⁻⁷. [Article](https://doi.org/10.1038/s41586-024-07571-1) |
| ArchMap (P083) | The paper reports scib-metrics 0.5.0 for reference-mapping evaluation, including sensitivity to query cell counts. The original 0.5.0 Benchmarker has a separate tested runtime. Java component scores are scoped to 0.3.3. [Article](https://doi.org/10.1038/s41588-026-02756-y) |
| popV (P093) | The lung and thymus workflows contain two executed Benchmarker calls. Each compared five representations using a donor-assay batch. The runs used different cell annotation columns and have no recorded scib-metrics edition. [Paper and code locators](../catalog-20261215/tool-uses.tsv) |

For the neural organoid atlas, the Java commands were compared with the original on all 5,691 cells of one released dataset, comprising three study batches and seven cell labels. Across 12 deposited embeddings and six metrics per embedding, the maximum absolute difference over 72 comparisons was 0.000003. The complete published atlas contains 1,770,578 cells.

For ArchMap, the packaged and directly invoked 0.5.0 Benchmarker agreed on both deposited embeddings of the authors’ 5,849-cell lung atlas subset. It contains 14 dataset batches and 58 level-five cell labels. The comparison covered ten metrics and three aggregates before and after scaling. Separately, the paper’s five-method reference table and two query-epoch tables contain 23 rows, 158 displayed component scores and 69 aggregates. They describe different populations and settings from this two-embedding subset.

The intestinal-atlas sensitivity analysis used all 23,121 cells of the available healthy neural compartment. Checking each cell exposed sensitivity of the original XLA CPU exponential to subnormal float32 weights. After matching that behavior, the maximum absolute error in per-cell LISI was 0.000180 across the unintegrated PCA and scVI representations. Median cLISI differed by at most 2.4 × 10⁻⁸. Native scVI PCR differed from the original by 1.67 × 10⁻⁶. These scores apply to the compartment and its supplied graphs. The full historical benchmark used 1,246,039 cells.

The popV notebook images contain 130 printed values across the two tissues and five embeddings. The thymus image labels one column KMeans ARI and displays values ranging from −2.19 to 20.60. These fall outside the adjusted Rand index range. The catalog records the historical labels and displayed scores. Reproducing those values as valid ARI would require resolving their provenance.

[Paper and tool tables](../catalog-20261215/README.md)
