# scArches label transfer on latent coordinates

Use `scarches-transfer` to assign weighted reference labels and calculate Euclidean uncertainty for cells that already share an atlas coordinate system. The Java command runs on Windows and Linux without a Python runtime. Build the current checkout with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Linux.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar scarches-transfer \
  --reference reference.tsv --query query.tsv --labels reference-labels.tsv \
  --label-prefix cell_type --neighbors 15 --out query-transfer
```

Both embedding tables start with `cell`, followed by identically named latent axes in the same order. Provide unique cell IDs and finite numeric coordinates. The label table starts with `cell` and has one row for every reference cell. Its order may differ. For example, a prefix of `cell_type` selects both `cell_type` and `cell_type_fine`. Give missing annotations an explicit label if they should participate in voting. Use an output directory that does not yet exist.

For each query, the command computes exact Euclidean distances to the reference. It takes the population standard deviation of the selected distances, uses the upstream scale `(2 / sd)²`, and normalizes `exp(−distance / scale)` across the neighbors. The winning label has the largest total weight. Its uncertainty is one minus that weight, floored at zero. Equal label probabilities are resolved in Unicode code-point order. ArchMap used 15 neighbors. The scArches package function defaults to 50. The optional `--min-probability 0.65` assigns `Unknown` when the winning probability is strictly below 0.65. ArchMap separately applies an uncertainty threshold to labels supplied by a chosen classifier. [ArchMap methods](https://doi.org/10.1038/s41588-026-02756-y) · [Pinned scArches functions](https://github.com/theislab/scarches/blob/66deab332e60407ac70f84375ab849b08a5dfab9/scarches/utils/knn.py)

`predictions.tsv` records one call per query cell and annotation with its winning probability, uncertainty and warning flags. `neighbors.tsv` records ranked reference cell IDs, distances and weights. `manifest.yaml` records the input and output hashes and the selected axes and label columns.

## Warnings and required actions

- **Ties at the last selected neighbor.** Java selects tied cells in reference-row order. A scikit-learn backend can choose a different tied neighbor. Compare the selected IDs before using a flagged result.
- **Identical neighbor distances.** The upstream scale becomes infinite and every neighbor receives equal weight. Inspect the labels in the neighborhood.
- **All weights underflow.** The source comparison yields zero winning probability and uncertainty one. The unscreened label is empty. With a positive probability cutoff it becomes `Unknown`. Exclude these calls and check the embedding scale. Cell-level flags and a count appear in the output, and warnings also go to standard error.
- **Input errors.** Exit 2 identifies invalid data, mismatched axes, missing reference cell IDs, or an unavailable output location. Correct the named cause and rerun in a fresh directory.

## Source comparison

The control uses 700 public PBMC cells from the Scanpy 1.9.1 example and its 50 precomputed PCA coordinates. Every fifth cell was held out for querying. All 560 reference cells and 140 query cells retain their original IDs. The independent control imported the original scArches functions from the paper-cited branch and used real AnnData and scikit-learn objects. It compared cell identities, neighbor ranks, distances and votes for three label columns. This checks the software on one shared embedding. It does not estimate clinical or biological prediction accuracy. [Complete comparison and versions](literature/scarches-transfer/QUALIFICATION.json) · [Public input and verified GCS restore](literature/scarches-transfer/REFERENCE-GCS.json)

| Neighbors | Minimum probability | Matching neighbor IDs and ranks | Matching annotation calls | Maximum absolute uncertainty difference |
|---:|---:|---:|---:|---:|
| 15 | Unscreened | 2,100 | 420 | 4.05 × 10⁻¹⁵ |
| 50 | 0.65 | 7,000 | 420, including 127 Unknown | 1.83 × 10⁻¹⁵ |

The table compares double-precision coordinates on both sides. Repeating the original functions on the stored single-precision coordinates preserved all neighbor ranks and calls on this dataset and changed uncertainties by up to 2.88 × 10⁻⁷.

## Scope in the three papers

ArchMap used scArches query mapping with scVI, scANVI or scPoli, followed by label transfer and uncertainty estimation. The native command covers its Euclidean weighted-neighbor calculation. To reproduce ArchMap’s filtered classifier labels, supply the same atlas embedding and apply the uncertainty threshold to the selected classifier’s predictions. The project’s scVI workflow supports separately documented model operations on a compatible Linux host. Keep local WSL disabled in this project. [ArchMap](https://doi.org/10.1038/s41588-026-02756-y) · [scVI workflows](../examples/scvi-workflow/README.md)

The Alzheimer’s study trained a separate scANVI query model for each of three external datasets and obtained labels from the model. In popV, scArches mapped queries into pretrained representations for scVI and scANVI. Those papers have separate model and input requirements. [Alzheimer’s study](https://doi.org/10.1038/s41588-024-01961-x) · [popV](https://doi.org/10.1038/s41588-024-01993-3) · [Frozen paper reviews](literature/scarches-transfer/SOURCE-ROLES.json)
