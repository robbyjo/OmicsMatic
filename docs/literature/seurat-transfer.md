# Transfer labels and numeric values in Java

Use `seurat-groups transfer` to assign a reference label to each query cell. You can project expression onto a reference PCA basis, supply a shared low-dimensional representation or reuse an existing scored anchor set. The Java calculation needs no R installation.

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

## Project expression before transfer

**Choose a compatible expression layer first.** Use one reference and one query, both with the same gene identifiers. Select features upstream. Each TSV has a header. Expression matrices have one row per cell, with `cell` first and genes across columns. Supply an ordered `feature` column in `features.tsv`. Matrix columns can differ in order. Every selected feature must appear once in both inputs. Labels must follow the reference row order.

| Input | Options | What Java does |
| --- | --- | --- |
| LogNormalize data for both matrices | `--projection log` | Standardizes with reference means and sample SDs. Clips above 10. |
| Signed SCT scale.data for both | `--projection sct` | Uses residuals directly. Also accepts the project's [prepared SCT matrix directories](seurat-multi.md#integrate-prepared-sct-residuals). |
| Reference SCT scale.data and integer query counts | `--projection sct --sct-model model.tsv --depths depths.tsv` | Calculates Pearson residuals from one supplied log-depth model and writes `query-residuals.tsv`. |

```sh
java -jar omicsmatic.jar seurat-groups transfer --projection sct --reference inputs/reference.tsv --query inputs/query.tsv --features inputs/features.tsv --labels labels.tsv --dims 20 --pca gram --k-anchor 4 --k-score 12 --k-weight 14 --minimum-score 0.5 --comparison gt --out mapped --no-config --no-log
```

These example settings use the size of the split-object controls below. Check the number of **distinct** anchored query cells before setting `--k-weight`. For another query from the same experiment, reuse the reference, feature order and settings in a fresh directory. Add `--values values.tsv` for numeric transfer.

Choose one basis for the reference and query.

* `--pca gram` (default) uses a dense, uncentered SVD equivalent to the dense Gram PCA target. `--pca exact` centers the reference again for the prcomp path. In both modes the query projects onto the fitted loadings. Check `projection-features.tsv` for omitted constant reference genes. A selection splitting tied singular values fails. Keep the complete tied block or omit it.
* `--pca saved --reference-pcs PCs.tsv --loadings loadings.tsv` uses the original unnormalized scores and matching loadings. First columns are `cell` and `feature`, respectively. Supply identical ordered PC headers and match the reference cell and panel order. Confirm the fit and scaling provenance. Java checks identifiers and shapes but cannot establish that both files came from the same fit.
* Use `--dims 20` for the first 20 columns or `--components 2,3,5` for specific one-based positions. On a saved subset, positions refer to the supplied columns and output keeps their names. Inspect `reference-pcs.tsv`, `query-pcs.tsv` and `loadings.tsv` before interpreting anchors. Dense fitting can require substantial heap. Reduce the reference or supply a saved fit if needed.

### Export from Seurat 5.6.0

The [exporter](../../tools/literature/seurat_transfer/export_projection.R) expects one unambiguous layer per active assay. Choose `"sct"` for prepared residuals, `"log"` for normalized expression, or `"model"` for reference residuals and **raw RNA query counts**. Export the original reference labels separately. For saved PCs add `reference.reduction="pca"` and use its complete ordered loading panel.

```r
source("tools/literature/seurat_transfer/export_projection.R")
export_projection(reference, query, features, "inputs", method="sct")
write.table(data.frame(cell=colnames(reference), label=reference$celltype),
            "labels.tsv", row.names=FALSE, sep="\t", qmethod="double")
```

For model mode the exporter writes `model.tsv` with columns `feature`, `theta`, `intercept`, `log_umi`, `residual_mean`, `min_variance`, `clip_min` and `clip_max`. The companion `depths.tsv` contains `cell` and `umi`. Use the full original library totals, including genes outside the panel. Verify the assay's nCount field or supply full totals separately. Java uses the intercept and log10 library depth to obtain the fitted mean, applies the variance floor, clips residuals to the square root of query size in both directions, subtracts the fitted gene means and applies the SCT clip range. The tested fit uses sctransform v1. Supply prepared residuals for multiple models, additional regressors or other residual definitions. This command does not train a model.

**If inputs are missing**, restore the named file and retry in a new directory (SKIP3). For FAIL2, correct counts, depth, panel, rank or basis before retrying. Do not substitute zero counts for missing features. R is optional for Java. Skip reference generation if the pinned packages cannot be installed.

### Check projection accuracy

The [Seurat controls](../../tools/literature/seurat_transfer/project.R) use pbmc_small and simulated data. They exercise two queries split after SCT, nonconsecutive PCs, saved bases and raw-count recomputation. Run from the repository root with R 4.6.1, Seurat 5.6.0, SeuratObject 5.4.0, sctransform 0.4.3, RANN, RcppAnnoy, Matrix and jsonlite. Use Python 3.10+ for the [checker](../../tools/literature/seurat_transfer/check_projection.py).

```sh
Rscript --vanilla tools/literature/seurat_transfer/project.R controls
python tools/literature/seurat_transfer/check_projection.py --jar omicsmatic.jar --controls controls --out checks
```

Across [nine cases](seurat-transfer/projection.json), all 1,760 ordered anchor pairs agreed with Seurat's RANN discovery. Fitted axes were aligned by sign only. Maximum absolute error across loadings and coordinates was below 6 × 10⁻¹². With exhaustive neighbors, class scores agreed within 2.18 × 10⁻⁷. Replaying the saved anchors and Annoy ranks agreed with the original TransferData outputs within 1.78 × 10⁻¹⁵.

**Exact and approximate searches can produce different scores.** In these controls, 71 of 8,916 neighbor positions differed. The largest absolute score change was 0.0896. All 646 predictions and threshold decisions agreed here. For borderline decisions, preserve the original ranks and review the individual scores. The controls test selected operations. They do not replicate the seven cohorts or establish their original settings.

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

For the Java calculation you may also supply plain TSVs directly. The coordinate mode starts after feature selection, normalization and projection. It does not fit an SCT model, run CCA, integrate multiple layers, apply high-dimensional anchor filtering, fit a bridge or execute MapQuery. [UMAP projection](umap-project.md) is a separate operation.

## Review results and errors

- `predictions.tsv` reports cell, predicted label, maximum score and missing weight. `scores.tsv` includes every class. Classes follow first appearance across the entire reference. Missing labels contribute no vote and their weight is never reassigned. **Discard assignments with a maximum score of zero.** The first class appears by the upstream tie rule even with no labeled support.
- `anchors.tsv` and `neighbors.tsv` preserve the pair and search order. `weights.tsv` stores positive weights only. Its one-based anchor number indexes data rows of `anchors.tsv`.
- `values.tsv` contains the optional weighted feature means. `decisions.tsv` is written only when both `--minimum-score` and `--comparison ge|gt` are provided.
- **SKIP3** means a required file is missing. Restore that file. **FAIL2** means the analysis failed. Check IDs, dimensions, row order, distances, the number of endpoints, duplicate coordinates and anchor scores. A zero radius, zero total weight or coincident score quantiles during discovery cannot produce defined weights. Correct the problem before retrying in a fresh output directory. Review `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`.

## Study scope

The [catalog](catalog-20261225-r15/tool-uses.tsv) records Seurat in 46 papers. Seven entries describe reference label transfer. Paragraphs below count body paragraphs starting at one in the verified PMC XML.

| Study | Reported use and limits |
| --- | --- |
| [P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/) | Human liver biopsy mapping uses FindTransferAnchors and TransferData with Seurat 5.3.1.0000 in paragraph 70. The mouse analysis and spatial protein mapping are separate. LoupeR export remains pending and requires a user-supplied licensed converter and eligible data. |
| [P093](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/) | The lung benchmark compares popV with Seurat label transfer. Paragraph 56 describes CCA integration and PCs. The Seurat edition is unspecified. |
| [P096](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631765/) | Paragraph 48 transfers brain reference annotations. The [author archive](gsea-catalog-sources/P096-author-code.zip), Script_11.R lines 67–78, uses LogNormalize and PCs 1–30 for FindTransferAnchors before TransferData. Retain the reported v.2.0 and check the original environment before assigning a version to the operation. Later discordance filtering is separate. |
| [P160](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) | [Supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597827.1/41588_2025_2352_MOESM1_ESM.pdf#page=55) page 55 names both functions for cross-dataset comparisons. The methods describe multiple Seurat versions. |
| [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) | Paragraphs 103–104 describe reference mapping and an inclusive score threshold of 0.7. Check the exact score field before applying it. |
| [P165](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447109/) | Paragraph 62 describes splitting a merged SCT object for transfer with shared features. Confirm the reference basis and residual recomputation settings independently. The version reported for averaging does not establish the transfer version. |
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
