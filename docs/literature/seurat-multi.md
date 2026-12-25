# Integrate multiple LogNormalize datasets with Seurat RPCA

Use `seurat-groups integrate-many` to combine two or more normalized single-cell datasets. The Java implementation finds reciprocal PCA anchors across **all pairs**, chooses a merge tree, then recomputes the weighting space at each merge. The output keeps cells in the original manifest order and corrects every gene column, including genes omitted from PCA. For a fixed reference with a separate query weighting space, use [pairwise integration](seurat-integration.md).

**Before running**, check that all matrices represent the same genes and LogNormalize layer. Keep the original counts for count models. Mixing batches can also remove biological differences. Check known markers and cell populations before using the integrated layer.

## Supply the datasets

Create a tab-separated manifest such as `datasets.tsv`. Relative paths resolve beside this file. List each dataset once. The row number determines its index for the tree.

```tsv
dataset	file
donorA	a.tsv
donorB	b.tsv
donorC	c.tsv
```

Each matrix starts with `cell` followed by identical, ordered gene names. Put one cell per row. Use globally unique IDs, for example by prefixing barcodes with the dataset name. Values must be finite and nonnegative. This workflow accepts dense expression matrices. Choose feature and cell subsets that fit comfortably in memory.

```sh
java -jar omicsmatic.jar seurat-groups integrate-many --datasets datasets.tsv --features features.tsv --dims 10 --k-anchor 5 --k-score 15 --k-weight 20 --out aligned
```

* Supply an ordered `feature` column, optionally followed by one-based `rank` from [integration feature selection](seurat-groups/features.md). Omit `--features` for all genes. During anchor discovery a feature must vary in every dataset. Check the retained list. The **full** expression panel is still corrected.
* For each input choose `--dims` (default 30) below its cell count and within the numerical rank. Avoid splitting tied singular values. Set `--k-anchor` (5) and `--k-score` (30) below each input cell count. Cross-dataset search uses pooled component scaling and L2 normalization unless `--l2 false` is specified.
* `--k-weight` (100) controls the number of distinct anchored query cells used per target. Check `steps.tsv` for every merge. When there are fewer anchor pairs than requested, Seurat lowers k to the pair count. If k still exceeds the number of distinct eligible endpoints, the analysis fails. Check cell overlap and choose a smaller k explicitly. Use k of at least two and a positive `--sd-weight` (1).
* Discovery uses dense exact SVD and exhaustive neighbor searches. Large studies can require substantial memory and time. Seurat's approximate searches and truncated PCA can yield different ranks. To preserve a particular original search, supply its anchors, tree and ranked distances as described below.

## Control the merge order

For datasets i and j with n and m cells and A forward anchors, the similarity is `2 A / min(n,m)` because the Seurat anchor set contains both directions. Automatic tree construction requires positive counts for every pair and uses complete linkage on the reciprocal similarities. By default the larger branch becomes the reference at each step. Ties retain the proposed direction.

Use `--tree requested.tsv` to supply the two-column merge matrix used by [Seurat IntegrateData](https://satijalab.org/seurat/reference/integratedata). A negative integer names an input dataset by one-based manifest position. A positive integer names a previous merge row. Consume each input and intermediate group exactly once. With `--preserve-order true`, the left branch always stays fixed and the right branch is corrected.

```tsv
left	right
-1	-2
1	-3
```

This example first combines A with B. The second step uses their integrated expression to correct C. A previously merged group can appear on either side. Anchor scores come from the original datasets. The correction vectors come from the current branch values, including negative values retained from earlier steps. At each merge, Java scales the joint matrix, recomputes PCs on the variable selected features and searches among distinct anchored query cells. The signed correction is the weighted sum of query minus reference anchor expression.

## Reuse anchors or replay ranks

With `--anchors anchors.tsv`, supply one forward row per pair of cells. Columns must be `cell1`, `cell2`, `score`. The first cell must belong to the earlier manifest dataset. Keep scores in [0,1] and rows in original order. Omit `--k-anchor`, `--k-score` and `--l2`. For fresh joint PCA weights, use the original feature list and dimensions.

For a complete replay, supply the **adjusted** tree, the matching forward anchors and the raw neighbor table, and keep the original k and kernel width. Omit `--features` and `--dims` because replay uses supplied distances. This reproduces the weighting and correction stages without reconstructing the neighbor search.

```sh
java -jar omicsmatic.jar seurat-groups integrate-many --datasets datasets.tsv --anchors aligned/anchors.tsv --tree aligned/tree.tsv --preserve-order true --neighbors aligned/neighbors.tsv --k-weight 20 --sd-weight 1 --out replay
```

The neighbor columns are `step`, `cell`, `rank`, `anchor_query`, `distance`. Within each one-based step, follow the query branch's current order (previous left branch then right branch). Each target needs exactly the step's effective k distinct anchored endpoints in increasing rank order, starting at one. Distances are finite, nonnegative and nondecreasing with a positive final distance. Check the original search settings before using externally supplied distances. The [R example](../../tools/literature/seurat_multi/reference.R) shows how to capture them.

## Read the audit

| File | Interpretation |
| --- | --- |
| `integrated.tsv` | Corrected expression with the original cell and gene order. |
| `datasets.tsv`, `features.tsv` | Manifest IDs and selected PCA features. Features are empty during full rank replay. |
| `anchors.tsv`, `pair-counts.tsv` | Forward anchors, scores, counts and pair similarities. |
| `proposed-tree.tsv`, `tree.tsv` | Proposed and executed directions. Read alongside `steps.tsv` for sizes, endpoints and effective k. |
| `step-features.tsv`, `neighbors.tsv` | Per-merge PCA features and raw neighbor ranks. Replay skips PCA. |
| `weights.tsv` | Each positive weight identifies the merge, target cell and both anchor cells in the actual direction of correction. |
| `manifest.yaml`, `analysis-status.json`, `WARNINGS.md` | Check input hashes, parameters, disposition and actions. Keep cell-level data private. |

**If a run stops**, read `WARNINGS.md` before proceeding. Exit 3 means to restore the missing input or skip the analysis. For exit 2 check the reported file, dimensions, ranks, anchor overlap or tree. Do not proceed with partial branches. Always retry in a new output directory. The Java workflow requires Java 17 or newer. R is only needed to reproduce the reference checks.

## Evidence and limits

[P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) and [P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) explicitly report reciprocal PCA. [P031](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872457/) and [R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) describe anchor integration. The Java profile covers unfiltered LogNormalize RPCA and all-object integration. Other approaches, including the canonical components in [P093](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/), SCT in [P096](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631765/) and sketch projection in [P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/), require their own workflows. The controls establish software behavior under stated settings. We did not repeat the authors' cohort analyses.

The comparison follows the [Seurat 5.6.0 R functions](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/integration.R), [weighting kernel](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/src/integration.cpp) and [R complete linkage](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/hclust.html). Run the following from the repository root with Seurat 5.6.0, SeuratObject 5.4.0, RANN and Python 3.10 or newer.

```sh
Rscript --vanilla tools/literature/seurat_multi/reference.R controls
python tools/literature/seurat_multi/check.py --jar omicsmatic.jar --controls controls --out comparisons
python tools/literature/seurat_multi/check_trees.py --jar omicsmatic.jar --out tree-checks
```

The optional tree comparison uses JDK 17 or later. It checks 540 generated trees with 5,008 merges against R, including tied similarities.

The [results](seurat-multi/RESULTS.json) cover the bundled 80-cell PBMC example split three ways, a four-way simulated merge with two previously corrected branches, and three unequal simulated groups. Discovery used identical scored anchors and trees across the controls. With exact PCA and RANN in the comparison, the maximum absolute expression difference was below 2.1 × 10⁻¹². With Seurat's default weighting search and PCA, three of 392 PBMC neighbor positions differed and the maximum absolute difference rose to 0.00311 (rounded). Replay of the original ranks and distances matched unmodified `IntegrateData` within 3 × 10⁻¹⁵ across all controls.
