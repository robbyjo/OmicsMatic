# Weighted nearest neighbors for paired cell measurements

Use `seurat-groups wnn` to combine two embeddings of the same cells, such as RNA and protein principal components. Java learns how much weight to give each measurement for each cell. It returns the ranked neighbors and two sparse graphs for downstream analysis. Prepare the embeddings first. Count normalization, dimensionality reduction, batch correction, clustering and UMAP are separate steps.

**Choose the search method before comparing results.** Java uses exact Euclidean search by default. Seurat 5.6.0 uses approximate Annoy searches. Differences in the first set of neighbors can change the weights and the final graph. Supply both search tables to reproduce the ranks from a particular Seurat run.

## Try seven cells

Save the first tab-separated block as `first.tsv`. Keep the labels `01` and `1` distinct.

```tsv
cell	pc1	pc2
01	1	0
1	1	1
2	0	1
3	-2	1
4	-1	-1
5	0	-2
6	1	-1
```

Save the second block as `second.tsv`.

```tsv
cell	pc1	pc2
01	1	2
1	-4	1
2	1	-2
3	1	-1
4	2	1
5	-1	-2
6	1	0
```

Replace `omicsmatic.jar` with your executable JAR. Choose a new output directory for each run. The first command normalizes each vector to unit length. The second uses the original coordinates, widens the kernel and increases the shared-neighbor cutoff.

```sh
java -jar omicsmatic.jar seurat-groups wnn --first first.tsv --second second.tsv --k 3 --range 5 --out joint
java -jar omicsmatic.jar seurat-groups wnn --first first.tsv --second second.tsv --k 3 --range 5 --l2 false --prune 0.2 --sd-scale 1.4 --first-dims 1:2 --second-dims 1:2 --out unscaled
```

Expect seven weight rows and 21 directed neighbors in each run. For cell `01`, `nearest_first` is about 0.76537 in `joint` and 1 in `unscaled`.

| Output | How to read it |
| --- | --- |
| `weights.tsv` | The `first` and `second` weights sum to one for each cell. The `nearest_*` columns give the nearest nonself distances and `sigma_*` the kernel widths. |
| `neighbors.tsv` | Each query cell has k other cells in rank order, starting at 1, with the joint distance. |
| `wknn.tsv` | A binary edge connects a pair if either cell selected the other. |
| `wsnn.tsv` | An edge carries the Jaccard similarity of two cells’ directed neighbor sets after applying the cutoff. |

Both sparse graphs list nonzero entries as `cell`, `neighbor` and `weight`. They include both directions and a diagonal of ones.

## Visualize weighted neighbors

Pass `joint/neighbors.tsv` directly to [Java UMAP](../umap-knn.md). Choose `uwot` for the input convention used by Seurat’s weighted neighbor workflow. The two adjacency tables have a different meaning and cannot be used as ranked distances.

```sh
java -jar omicsmatic.jar cell-embed --method umap --engine java --knn joint/neighbors.tsv --knn-mode uwot --min-dist 0.3 --seed 42 --out joint-map
```

For the seven cells above, check for seven coordinate rows and 14 undirected edges. Check `WARNINGS.md` when present.

## Prepare the two reductions

Use separate TSV files for `--first` and `--second`. Each header starts with `cell` followed by uniquely named components in their original order. Use finite decimal coordinates. IDs must be unique, nonempty and case-sensitive, with no surrounding whitespace or reserved `NA` values. Both files must contain the same IDs. Java aligns the second reduction by ID and reports any reordering. The first file sets the output order.

By default, each reduction uses all components. `--first-dims` and `--second-dims` accept one-based inclusive ranges counting only component columns. Select at least two per reduction. Keep any component you intend to omit in its original position when applying the following ranges.

| Study | Inputs to the neighbor calculation | Selection |
| --- | --- | --- |
| [P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) | RNA and antibody principal components (PCs) corrected separately with Harmony | Repeat the analysis independently for each hashtag subset. Confirm the original PC counts because the methods do not specify them. |
| [P082](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/) | RNA PCs after SCTransform and protein PCs after centered log-ratio normalization and scaling | Use `--first-dims 1:30 --second-dims 1:18`. Two-dimensional plot coordinates cannot recover those PCs. |
| [P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) | Harmony-corrected RNA PCs and chromatin accessibility latent semantic indexing (LSI) components | Use `--first-dims 1:50 --second-dims 2:50` on the two 50-column reductions. Omit the first accessibility component after correction. The earlier 20-PC RNA analysis was a separate step. |

## Configure and interpret the calculation

The [Seurat 5.6.0 R implementation](https://github.com/satijalab/seurat/blob/v5.6.0/R/clustering.R) and [shared-neighbor calculations](https://github.com/satijalab/seurat/blob/v5.6.0/src/snn.cpp) define the reference. Check the study’s settings before using the software defaults.

1. `--l2 true` normalizes each selected vector separately. Use `--l2 false` to preserve its scale. Choose **3 ≤ k < range ≤ cell count**. In the first search, `--k 20` includes the query itself. Average the other k − 1 neighbors to predict each reduction twice, once with neighbors from that reduction and once with neighbors from the other reduction.
2. For each modality, subtract the nearest nonself distance from each distance or prediction error and floor the result at zero. To estimate the kernel width, find the k lowest positive Jaccard similarities among the initial k-member sets. Include every tie at the cutoff. Average the k largest adjusted distances in this pool, then multiply by `--sd-scale` (positive, default 1).
3. Affinity is exp(−adjusted distance / width). Divide the within-modality prediction affinity by the cross-modality prediction affinity plus 0.0001. Cap each ratio at 200, exponentiate the two values and divide each by their sum to get the cell’s two weights.
4. The second search uses `--range 200`, again including the query. Remove the query and combine both candidate lists. Rank the candidates by decreasing weighted sum of their two affinities. The joint distance is √((1 − similarity) / 2). Keep k neighbors. Exact search breaks distance ties in first-file order. Equal joint similarities preserve candidate order, starting with the first modality.
5. For the shared-neighbor graph, divide the number of common neighbors by the size of the union. Keep positive similarities at or above `--prune`, which defaults to 1/15. For a custom threshold, enter a decimal between 0 and 1 inclusive.

### Use the original neighbor searches

Exact search compares every pair of cells. Computation grows quadratically with cell count. To reuse existing searches, add `--first-knn first-knn.tsv --second-knn second-knn.tsv`. Keep the embedding files and supply a separate rank table for each modality. The [R reference script](../../../tools/literature/seurat-wnn/reference.R) demonstrates export in `write_knn`.

| Columns | Required content |
| --- | --- |
| `cell`, `rank` | Each query ID with consecutive ranks 1 through range, in order. |
| `weight_cell`, `weight_distance` | The ID and Euclidean distance from the k-neighbor search at ranks 1 through k. Write `NA` in both columns at all higher ranks. |
| `candidate` | The ID at this rank from the separate range-neighbor search. |

Each search starts with the query itself at distance zero and lists distinct IDs in increasing distance order. The first k entries of the wider search can differ from the k-neighbor search. Preserve both. Java checks supplied distances against selected coordinates with tolerance 0.000002 × max(1, distance) for single-precision rounding. Retain the original search settings, software versions and input hashes to establish provenance.

## Warnings and recovery

Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` even after exit 0. Confirm the search method, cell count, component selection, normalization and input hashes.

- **SKIP3** indicates an unavailable prerequisite or unsupported method. Restore missing files. If only one rank table was supplied, provide both or omit both to choose exact search. The Seurat 5.6.0 control failed at `rowSums` with smoothing enabled. Java skips `--smooth true`. Use the default `--smooth false` only for an unsmoothed analysis.
- **FAIL2** indicates an input, option or calculation error. Check ID membership, duplicate coordinates, finite values, zero norms under L2 normalization, kernel widths, search ranks and distances. For small inputs, reduce k and range within the stated bounds. Fix the cause and retry in a new directory.

## Verify both search modes

The Java calculation runs without R or Python. To check it from the repository root, use Java 17 or newer, Python 3.11 or newer, and R with Seurat 5.6.0. Make `java` and `Rscript` available on PATH or supply their paths with `--java` and `--rscript`.

```sh
python -B tools/literature/seurat-wnn/check.py --jar omicsmatic.jar --out checks
```

The [verifier](../../../tools/literature/seurat-wnn/check.py) compares Java using exported Annoy ranks against Seurat’s `FindMultiModalNeighbors`. It checks Java exact search independently against exhaustive Python calculations. Each comparison requires matching IDs, ranked neighbors and graph edges. It checks numerical fields at relative tolerance 10⁻¹⁰ and absolute tolerance 10⁻¹⁰, allowing absolute error up to 3 × 10⁻⁸ for square-root distances near zero. Inspect `comparison.json` for file hashes, errors and search differences.

The synthetic controls below used R 4.6.1, SeuratObject 5.4.0 and RcppAnnoy 0.0.23. The study labels identify the selected dimensions. The two rightmost columns compare Annoy with exact search. A different rank can leave the selected set intact.

| Synthetic control | Cells | Dimensions | Directed neighbors | Changed rank positions | Replaced directed edges |
| --- | ---: | --- | ---: | ---: | ---: |
| P082 dimensions | 272 | 30 + 18 | 5,440 | 184 | 13 |
| P187 dimensions | 300 | 50 + 49 | 6,000 | 94 | 7 |
| Unnormalized | 90 | 7 + 5 | 720 | 17 | 2 |

### Recheck the public liver study

Save the [harmonized liver object](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296875/suppl/GSE296875_allwells_RNA-ATAC-jointpass-UMI1000-harmonized_WNN_azimuth.rds) from [GSE296875](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875) as `study.rds`. Before loading, verify its size of 8,534,583,098 bytes and SHA-256 of `6af74b7dbdd3839841f90cb7f3e47a3184b4dd3dd02242f6f3bdbd14533cfcab`. Allow sufficient memory for the decompressed R object. Keep study files and intermediate results private.

```sh
Rscript --vanilla tools/literature/seurat-wnn/extract.R study.rds reductions
```

The [extractor](../../../tools/literature/seurat-wnn/extract.R) selects 512 evenly spaced rows in stored order, matches the remaining reductions by cell ID and replaces the identifiers with local labels. Check `reductions/inventory.tsv` before running the next command. In the verified archive, reduction 3 is `dXbg_pca_harmony` and reduction 7 is `peaks_lsi_harmony`. Both have 68,398 rows and 50 columns. The stored command uses RNA dimensions 1–50 and LSI dimensions 2–50, k = 20, range = 200, L2 normalization, scale 1, pruning at 1/15 and no smoothing.

```sh
python -B tools/literature/seurat-wnn/check.py --jar omicsmatic.jar --liver reductions/reduction-3.tsv reductions/reduction-7.tsv --out liver-checks
```

On these 512 cells, Java reproduced every one of the 10,240 ranked neighbors and both sparse graphs from Seurat when given its search results. Java exact search agreed with exhaustive Python search. Comparing exact search with Annoy, 2,314 rank positions changed, while 145 directed edges were replaced. The two searches retained 10,095 directed edges in common.

**This comparison builds a new graph on 512 cells.** Restricting the search population changes the available neighbors. The original full-cohort graph, clusters and UMAP coordinates remain outside this check.
