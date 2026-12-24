# Transfer labels and numeric values in Java

Use `seurat-groups transfer` to assign a reference label to each query cell. You can supply a shared low-dimensional representation or reuse an existing scored anchor set. The Java calculation needs no R installation.

**Keep the reference order, anchor order and coordinate system.** Class scores are weighted votes. They depend on which labels are present in the reference. They are not calibrated probabilities. Check missing weight, tied predictions and the suitability of the reference before interpreting any assignment.

## Try a small example

Save the following tab-separated files in an empty directory. Use the installed executable JAR in place of `omicsmatic.jar`. The two runs differ only in how they handle a score exactly at the cutoff.

`labels.tsv`

```tsv
cell	label
r1	GroupB
r2	GroupA
r3	GroupA
r4	GroupB
```

`query.tsv`

```tsv
cell	PC1	PC2
q1	0	1
q2	2	1
q3	6	1
q4	5	1
```

`anchors.tsv`

```tsv
reference_cell	query_cell	score
r1	q1	1
r2	q1	1
r3	q2	0.6
r4	q3	1
```

```sh
java -jar omicsmatic.jar seurat-groups transfer --query query.tsv --labels labels.tsv --anchors anchors.tsv --k-weight 2 --minimum-score 0.5 --comparison ge --out inclusive --no-config --no-log
java -jar omicsmatic.jar seurat-groups transfer --query query.tsv --labels labels.tsv --anchors anchors.tsv --k-weight 2 --minimum-score 0.5 --comparison gt --out strict --no-config --no-log
```

The first query has two equally weighted labels. `GroupB` occurs first in the reference, so it wins with a score of 0.5. All four predictions pass the inclusive cutoff. Three pass the strict one. The unfiltered prediction tables are identical. Query `q4` has no anchor of its own and receives its label through its neighbors.

## Find anchors from coordinates

Start with a single reference and query in a shared projected space. Supply the original projected coordinates with the selected components in the same order. Independently fitted PC axes and coordinates from unrelated UMAP plots are unsuitable. This example assumes at least 31 cells per input and 50 distinct anchored query cells.

```sh
java -jar omicsmatic.jar seurat-groups transfer --reference reference.tsv --query query.tsv --labels labels.tsv --k-anchor 5 --k-score 30 --l2 true --k-weight 50 --sd-weight 1 --out mapped
```

All input files are UTF-8 TSVs with unique column names. Use exact, unpadded cell IDs. Numeric fields must be finite.

| Input | Columns and constraints |
| --- | --- |
| `--labels` | `cell`, `label` in full reference order. Use the literal `NA` for a missing class. Include at least one observed label. |
| `--query` | `cell` followed by the weighting coordinates. Cell order defines the output order. |
| `--reference` | `cell` followed by the same coordinate columns, in label row order. Use only for discovery. |
| `--anchors` | Alternative to `--reference`. Supply `reference_cell`, `query_cell`, `score` with distinct pairs and scores in [0,1]. Retain the original anchor row order. |
| `--neighbors` | Optional `cell`, `rank`, `anchor_query`, `distance`. Supply exactly `k-weight` distinct anchored endpoints per query in consecutive one-based rank order. Distances must be nondecreasing and agree with Euclidean distances on the supplied coordinates. The command checks distances but cannot certify which search produced them. |
| `--values` | Optional `cell` then named numeric features in label row order. All features use the same weights, including references missing a categorical label. |

The native discovery path uses the unfiltered single-layer case of [FindTransferAnchors](https://satijalab.org/seurat/reference/findtransferanchors). `--l2 true` normalizes nonzero rows for discovery only. The mutual pairs use the first `k-anchor` cross-dataset neighbors in each direction. Scores count the shared neighbors of each pair in both datasets using `k-score` per dataset, including the focal cell in the within-dataset search. Scores are scaled between the first and 90th percentiles with R type 7 interpolation and clipped to [0,1]. Both neighborhood sizes must be smaller than each dataset. Discovery uses exhaustive distances, with input order breaking ties. Search time grows quadratically with cohort size. For larger data use previously exported anchors and ranks.

For weighting, each query ranks distinct anchored query cells in the original query coordinates, including itself if anchored. The Java search uses single-precision Euclidean distances and first anchor occurrence to break ties. Seurat normally uses approximate Annoy search. Use the original ranks for a faithful replay. The radius is the distance to the `k-weight`th distinct endpoint. Expand each endpoint in original anchor order and stop at `k-weight` anchor rows. Even a zero score consumes a slot. A row at distance `d` with anchor score `s` gets raw weight `1 - exp(-(1 - d/radius) * s / (2/sd.weight)^2)`. Normalize the weights within each query. See the original [R code](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/integration.R#L4618-L4655) and [C++ kernel](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/src/integration.cpp#L189-L278).

## Use Seurat inputs

The [optional R exporter](../../tools/literature/seurat_transfer/export.R) takes an ordinary Seurat 5.6.0 single-layer PCA transfer anchor set, a named label vector in reference order and optional feature-by-reference values. It reads the stored projected PCs and reruns the Annoy query search with the requested settings. This is a new search. Use the original rank file if you have one. This example assumes normalized objects, shared features, and a suitable number of cells and features. Replace the metadata field and settings with your own.

```r
source("tools/literature/seurat_transfer/export.R")
anchors <- Seurat::FindTransferAnchors(reference=reference, query=query,
    features=shared_features, dims=1:20, nn.method="rann")
labels <- setNames(reference$cell_type, colnames(reference))
export_seurat_transfer(anchors, labels, "inputs", k.weight=50)
```

```sh
java -jar omicsmatic.jar seurat-groups transfer --query inputs/query.tsv --labels inputs/labels.tsv --anchors inputs/anchors.tsv --neighbors inputs/neighbors.tsv --k-weight 50 --out replay
```

For the Java calculation you may also supply plain TSVs directly. The command starts after feature selection, normalization and projection. It does not fit an SCT model, run CCA, integrate multiple layers, apply high-dimensional anchor filtering, fit a bridge or execute MapQuery. [UMAP projection](umap-project.md) is a separate operation.

## Review results and errors

- `predictions.tsv` reports cell, predicted label, maximum score and missing weight. `scores.tsv` includes every class. Classes follow first appearance across the entire reference. Missing labels contribute no vote and their weight is never reassigned. **Discard assignments with a maximum score of zero.** The first class appears by the upstream tie rule even with no labeled support.
- `anchors.tsv` and `neighbors.tsv` preserve the pair and search order. `weights.tsv` stores positive weights only. Its one-based anchor number indexes data rows of `anchors.tsv`.
- `values.tsv` contains the optional weighted feature means. `decisions.tsv` is written only when both `--minimum-score` and `--comparison ge|gt` are provided.
- **SKIP3** means a required file is missing. Restore that file. **FAIL2** means the analysis failed. Check IDs, dimensions, row order, distances, the number of endpoints, duplicate coordinates and anchor scores. A zero radius, zero total weight or coincident score quantiles during discovery cannot produce defined weights. Correct the problem before retrying in a fresh output directory. Review `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`.

## Study scope

The [catalog](catalog-20261224/tool-uses.tsv) records Seurat in 46 papers. Seven entries describe reference label transfer. Paragraphs below count body paragraphs starting at one in the verified PMC XML.

| Study | Reported use and limits |
| --- | --- |
| [P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/) | Human liver biopsy mapping uses FindTransferAnchors and TransferData with Seurat 5.3.1.0000 in paragraph 70. The mouse analysis and spatial protein mapping are separate. LoupeR export remains pending and requires a user-supplied licensed converter and eligible data. |
| [P093](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/) | The lung benchmark compares popV with Seurat label transfer. Paragraph 56 describes CCA integration and PCs. The Seurat edition is unspecified. |
| [P096](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631765/) | Paragraph 48 transfers brain reference annotations. Retain the reported v.2.0 and check the original environment before assigning a version to the operation. Later discordance filtering is separate. |
| [P160](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) | [Supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597827.1/41588_2025_2352_MOESM1_ESM.pdf#page=55) page 55 names both functions for cross-dataset comparisons. The methods describe multiple Seurat versions. |
| [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) | Paragraphs 103–104 describe reference mapping and an inclusive score threshold of 0.7. Check the exact score field before applying it. |
| [P165](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447109/) | Paragraph 62 uses shared-feature anchors after SCT. The version reported for averaging does not establish the transfer version. |
| [R016](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/) | Paragraph 65 uses 20 PCs for cross-species transfer with Seurat 5.3.0 and a strict score threshold above 0.5. |

## Independent checks

Run the [comparison](../../tools/literature/seurat_transfer/check.R) with Seurat 5.6.0, SeuratObject 5.4.0, RANN and jsonlite in the R library. Use a new directory.

```sh
Rscript --vanilla tools/literature/seurat_transfer/check.R java omicsmatic.jar transfer-checks
```

[Recorded results](seurat-transfer/RESULTS.json) cover the 80-cell SeuratObject example (48 reference, 32 query) and a simulated example (110 reference, 82 query, 12 missing reference labels). R 4.6.1 loaded a SeuratObject binary built under R 4.6.0, which issued a compatibility warning. All checks ran on both JARs.

- Discovery matched all 267 ordered pairs and scores against RANN-based anchor finding. All 114 predicted labels and cutoff decisions matched [TransferData](https://satijalab.org/seurat/reference/transferdata) in each mode.
- Exact Java search matched all 1,714 neighbor identities from independent RANN searches. Against Seurat’s C++ weighting kernel with RANN distances, the largest absolute difference in a weight, score or numeric transfer was below 1.78 × 10⁻⁷.
- The default Annoy search selected three different ranks in two public-example queries. Maximum absolute differences were 0.000318 or less for weights and 0.000240 or less for transferred numeric values. Replaying Annoy ranks reduced the largest absolute difference across both examples to below 9 × 10⁻¹⁶.

These are software comparisons. They do not establish agreement with historical study fits or validate the biological assignments.
