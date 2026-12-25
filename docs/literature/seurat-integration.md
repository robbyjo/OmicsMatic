# Integrate two single-cell RNA expression matrices

Use `seurat-groups integrate` to align a query to a fixed reference and inspect the corrections for each query cell. Java 17 or newer is sufficient. Start with two already normalized **LogNormalize** layers. For reference annotations or continuous predictions use [transfer](seurat-transfer.md).

**Check the layer and direction first.** The command preserves the reference, subtracts signed batch differences from the query and retains negative results. Using counts, SCT residuals or a different normalization changes the calculation. Keep original counts for count models. Review `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` in the output directory. Check cell-type mixing, marker preservation and possible loss of biological variation before using the corrected matrix.

## Discover reciprocal PCA anchors

```sh
java -jar omicsmatic-0.4.1.jar seurat-groups integrate --reference reference.tsv --query query.tsv --features features.tsv --dims 6 --k-anchor 5 --k-score 10 --k-weight 10 --out aligned
```

Use tab-separated files with headers. Put one cell in each row, with `cell` first and unique gene names in identical order in the two files. Cell IDs must be unique across both datasets. Prefix barcodes with dataset IDs if needed. Use finite nonnegative expression values. This orientation is the transpose of a typical Seurat assay.

* Select an ordered subset with `--features`. Supply `feature` alone or the `feature` and consecutive one-based `rank` columns from [integration-features](seurat-groups/features.md). Omitting the file selects all columns. Only features that vary in both matrices enter the two PCAs. The command reports exclusions and corrects **all** expression columns.
* Set `--dims` (default 30) below both cell counts and within both numerical ranks. Choose a cutoff that keeps tied singular values together. Set `--k-anchor` (5) and `--k-score` (30) below both cell counts. The profile uses unfiltered reciprocal PCA anchors and pooled component scaling with L2 normalization for cross-dataset search by default. Use `--l2 false` to turn both off.
* Set `--k-weight` (100) between 2 and the number of distinct anchored query cells. If too few cells have anchors, review overlap and reduce this setting explicitly. Use a positive `--sd-weight` (1). Duplicate coordinates can give a zero radius. Zero kernel mass also stops the calculation. Inspect ranks and scores before adjusting parameters.
* Weighting uses the **query PCA** as an explicit Seurat `weight.reduction`. Pass `--weight-space` to use another numeric matrix with `cell` first and one or more coordinates in query order. It must describe the query cells in the intended weighting space. Signed coordinates are allowed.

The Java implementation scales each object separately with sample SD and an upper cap of 10. It uses a centered exact SVD for each object's scores and projects the other object's scaled features onto the loadings. Within-object ranks use the original scores. Cross-object ranks use the reciprocal projections. Mutual neighbors receive scores from shared neighborhoods. This dense implementation uses exhaustive distance searches. Start with selected cells and features that fit in memory. Use [multi-sample integration](seurat-multi.md) for merge trees and joint PCA weights. CCA, SCT and approximate IRLBA and Annoy searches require the original software.

## Preserve an existing search

```sh
java -jar omicsmatic-0.4.1.jar seurat-groups integrate --reference reference.tsv --query query.tsv --anchors aligned/anchors.tsv --weight-space aligned/weight-space.tsv --neighbors aligned/neighbors.tsv --k-weight 10 --out replay
```

Use one direction of scored pairs, in the original order. Supply `reference_cell`, `query_cell`, `score` in that order with scores in [0,1]. Include every query cell in the weighting space. For each query in order, list exactly k distinct anchored query cells in `neighbors.tsv` with columns `cell`, `rank` (from 1), `anchor_query` and `distance`. Keep ties in the original order. Distances are checked against the coordinates. Without this file Java searches exhaustively using single-precision coordinates. Different candidate sets or rank ties can affect the correction. The [comparison script](../../tools/literature/seurat_integration/check.R) shows how to export these inputs from R.

The kth distance defines the radius. Expanding ranked endpoints can produce multiple anchor rows per endpoint. Even zero-score rows consume places in the first k. Each query's positive weights sum to one. For a gene, the correction is the weighted sum of the anchor query expression minus its paired reference expression. The output equals the original query value minus that correction.

| File | What to verify |
| --- | --- |
| `integrated.tsv` | Reference rows first and corrected queries second, both in input order |
| `corrections.tsv` | Signed differences for the query, with the same genes |
| `features.tsv` | PCA features retained during discovery |
| `anchors.tsv`, `weight-space.tsv`, `neighbors.tsv` | Cell IDs, score, search coordinates and neighbor order for replay |
| `weights.tsv` | Query `cell`, one-based `anchor` row and positive `weight` |

**If analysis is skipped**, restore the missing input indicated by the warning and retry in a new output directory (exit 3). Invalid inputs or unusable dimensions require correction before retrying (exit 2). Review the manifest and warnings on success. Treat the matrices and cell identifiers as private.

## Evidence and scope

The methods of [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) and [P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) explicitly mention reciprocal PCA. P051 uses several Seurat versions across analyses. [P031](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872457/) and [R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) describe integration using anchors. [P093](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/) describes a related workflow using canonical components. These links explain method selection. The tests evaluate Seurat 5.6.0 on independent controls. They do not reproduce study cohorts or establish equivalence across releases.

The reference is pinned to the [R integration functions](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/integration.R) and [native weighting and correction kernels](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/src/integration.cpp). See also the upstream [anchor](https://satijalab.org/seurat/reference/findintegrationanchors) and [integration](https://satijalab.org/seurat/reference/integratedata) documentation.

Reproduce the [numerical checks](seurat-integration/RESULTS.json) from the repository root with Seurat 5.6.0, SeuratObject 5.4.0 and their dependencies including RANN.

```sh
Rscript --vanilla tools/literature/seurat_integration/check.R java build/cli/omicsmatic-0.4.1.jar new-checks
```

The controls are the bundled 80-cell PBMC matrix and a simulated 192-cell matrix with a shift in 20 genes, tested with and without L2 normalization. Discovery uses RANN for the reference ranks, then Seurat's original weight and integration kernels. Replay compares the original Annoy ranks with the full `IntegrateData` result. For the PBMC control 11 of 320 ranked positions differed between Annoy and RANN. This changed expression by up to 0.0241 when comparing native discovery with the original Annoy run. Supply the original ranks for faithful replay. See `checks.tsv` for both the matched-search error and the difference from the original approximate search.
