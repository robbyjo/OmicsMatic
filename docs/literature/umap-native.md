# UMAP in Java

[Fit a UMAT layout](umat.md) from component scores or saved adjacent-stage neighbours. Check the stage order and overlapping graph blocks before use. P104 cites P021 for this method.

To place new observations onto a fixed layout, use [UMAP query projection](umap-project.md). Save the original reference matrix, results.tsv and fit settings together.

Use `cell-embed --method umap --engine java` to lay out a feature matrix, a precomputed distance matrix, [ranked neighbor distances](umap-knn.md) or an existing weighted neighborhood graph in two or three dimensions. The Java engine runs locally without Python. Omitting `--engine java` keeps the original Python adapter and its own version requirements.

**Check the input representation first.** The [review of 48 uses in 47 papers](umap-native-papers.tsv) includes new fits, existing layouts, overlays and subgroup selection. For R053, [calculate PCA after integration](seurat-groups/pca.md) and verify the selected components before using scores.tsv as the matrix. The [current catalog](catalog-20261226-r2/README.md) links the study and supplement. The input column in the earlier review recommends what to check for each record. It does not assert that the authors ran this Java command. P009 and P161 report UMAP 0.5.3. Host package versions alone cannot establish which UMAP implementation ran. For P009 retain the distinction between a BBKNN graph and the separate single-batch analysis. For P159 use the projected principal components for the intended group. A new embedding cannot recover a particular published view without its original inputs and settings.

## Fit and replay a layout

Supply an unquoted tab-separated file with a header. Use `obs_id` or `cell` followed by unique feature names and finite numeric columns. Each row represents one observation. Match preprocessing, scaling, feature choice and observation order to the intended analysis. Identifiers must be unique, nonblank and free of surrounding whitespace and double quotes. Input tables can be gzip compressed. Choose a fresh directory for each run.

```text
java -jar omicsmatic.jar cell-embed --method umap --engine java --matrix points.tsv --neighbors 8 --epochs 200 --seed 42 --out map --no-config --no-log

java -jar omicsmatic.jar cell-embed --method umap --engine java --nodes map/nodes.tsv --graph map/graph.tsv --epochs 200 --seed 42 --out replay --no-config --no-log
```

The second command skips neighbor search. Retain `nodes.tsv`, `graph.tsv` and the manifest together. A fixed seed, row order and layout settings allow the same Java build to replay the fit. `initial.tsv` records the scaled starting positions. Supplying those positions changes random draws when the first run used random or spectral initialization.

## Start from precomputed distances

For a square table of dissimilarities, use `--metric precomputed`. Give the first column the header `obs_id`. The remaining headers must list the row IDs in order. Both triangles must agree exactly, all values must be nonnegative and finite in float32, and all diagonal entries must be zero. The table may have up to 16 million distance cells. The neighbor search ranks the supplied distances directly after rounding to float32. When distances tie it uses input order, which may differ from other implementations.

```text
java -jar omicsmatic.jar cell-embed --method umap --engine java --metric precomputed --matrix fused/distances.tsv --neighbors 8 --epochs 200 --init random --seed 42 --out map --no-config --no-log
```

See [the P195 example](snf.md) for the input and a comparison against umap-learn. For fused similarities, review the original diagonal and the distance convention before fitting. The graph input below expects connectivities.

## Start from a batch-balanced graph

For this example `points.tsv` has three numeric components. The metadata table has matching `obs_id` and `batch` columns and at least three observations per batch. Use the [BBKNN guide](../bbknn.md) when selecting the graph parameters.

```text
java -jar omicsmatic.jar bbknn exact --edition 1.5.1 --embedding points.tsv --metadata metadata.tsv --cell-col obs_id --batch-col batch --neighbors-within-batch 3 --n-pcs 3 --metric euclidean --out balanced --no-config --no-log

java -jar omicsmatic.jar cell-embed --method umap --engine java --nodes balanced/cells.tsv --graph balanced/connectivities.mtx --epochs 200 --seed 42 --out balanced-map --no-config --no-log
```

Use `--nodes` with a one-column `obs_id` table or BBKNN's two-column `cell`, `batch` table. Matrix Market indices are one-based in that row order. An edge table uses `source`, `target`, `weight` and lists each undirected pair once. A real coordinate Matrix Market file uses either `symmetric` with one triangle or `general` with both directions and exactly equal weights. Graph mode expects positive connectivity weights no greater than one. Omit self-edges. For ranked distances use [`--knn` with `--knn-mode`](umap-knn.md). Neighbor indices alone do not determine the required distances.

## Controls and output

| Option | Default | Meaning |
| --- | --- | --- |
| `--metric`, `--neighbors` | euclidean, 15 | Exact Euclidean, cosine or precomputed distances. The count includes self. Values at or above the row count are reduced to one less than that count with a warning. |
| `--local-connectivity`, `--set-op-mix-ratio` | 1, 1 | Interpolated neighbor rank and fuzzy union fraction. Zero mix gives intersection. These and the search options apply only to matrices. |
| `--components`, `--seed` | 2, 1 | Choose 2 or 3 dimensions and an unsigned 32-bit seed. |
| `--init` | spectral | Choose spectral, random or supplied. For supplied, add `--initial` with `obs_id`, `UMAP1`, `UMAP2` and, in 3D, `UMAP3`. IDs are matched before scaling. |
| `--min-dist`, `--spread` | 0.1, 1 | Require positive spread and minimum distance from zero through spread. The default uses the reference fit. Other curves use damped least squares on 300 distance samples. |
| `--epochs` | 500 through 10,000 rows, then 200 | Accepts 2 to 1,000,000. The short runs in validation exercise early updates. |
| `--learning-rate`, `--negative-sample-rate`, `--repulsion-strength` | 1, 5, 1 | Positive initial learning rate, integer negative sampling rate and repulsion multiplier. |

Read `results.tsv` in input order. Inspect the manifest for input hashes, retained edge count, curve and layout controls. The graph export contains the full graph before pruning. Training drops edges below the maximum weight divided by the epoch count, using the default epoch count for runs of ten epochs or fewer. Matrix fits also write `bandwidths.tsv` with each row's scale (sigma) and distance offset (rho).

**Warnings and recovery**

- **NA coordinates** mark isolated observations after pruning. Check the graph and weights. More epochs can retain weak edges. Keep the observation IDs and exclude missing positions from plots.
- **SKIP3** means an input is unavailable. Restore the named file and rerun in a new directory.
- **FAIL2** means the run failed. Check the console and `WARNINGS.md` when present. Correct duplicate IDs, unmatched initial coordinates, graph asymmetry or invalid parameter ranges. If spectral initialization fails to converge, try `--init random` and record the change. Failed and skipped analyses publish no result coordinates.

Use at least three observations. Exact search requires at most 200 million pairwise feature comparisons and 10 million neighbor slots. Ties follow input order. Cosine distance two disconnects a pair. Reduce the neighbor count if there are too few eligible observations. Graph mode accepts up to 100,000 nodes. Available memory and runtime also depend on edge count and epochs. For large graphs, supply unique starting coordinates if using custom initialization.

## Validation and limits

The [reference check](../../tools/literature/umap_native/check.py) uses [umap-learn 0.5.3](https://pypi.org/project/umap-learn/0.5.3/) on synthetic 64-row fixtures. Run it in a separate Python 3.11 environment with NumPy 1.26.4, SciPy 1.11.4, scikit-learn 1.3.2, Numba 0.59.1 and PyNNDescent 0.5.13. Set `NUMBA_NUM_THREADS=1` and use `python tools/literature/umap_native/check.py --java PATH_TO_JAVA --jar PATH_TO_JAR --report NEW.json`. These dependencies apply only to the comparison.

| Input | Undirected edges | Largest weight difference | Seven-neighbor overlap with reference after 200 epochs |
| --- | ---: | ---: | ---: |
| Euclidean, 2D | 294 | 7.16 × 10⁻⁷ or less | 75.9% |
| Cosine, 3D | 291 | 8.98 × 10⁻⁶ or less | 83.5% |
| Supplied graph, 2D | 260 | 0 | 94.0% |
| Supplied graph, 3D | 260 | 0 | 95.8% |

Every graph had the expected edge set. On the supplied graph with identical input positions the largest absolute coordinate differences after two epochs were 9.54 × 10⁻⁷ in 2D and 4.77 × 10⁻⁷ in 3D. The 200-epoch coordinates diverged by up to 19.24 units on an individual axis. The table reports the average fraction of each point's seven closest neighbors shared by the two final layouts. Repeated Java runs produced identical tables. Replaying the exported matrix graphs reproduced the Java layouts exactly.

The reference comparisons use random starts for feature matrices and supplied starts for graph tests. Separate Java tests check spectral eigenvectors, disconnected graphs and deterministic output. A sparse eigensolver uses a residual threshold of 10⁻⁷ with at most 96 projections. Small components use seeded positions. Above twice the number of dimensions in disconnected components, Java places the components on a deterministic grid. Signs, rotations and component placement can differ between implementations. Avoid interpreting absolute coordinates or separation between disconnected components as biological measurements.

The tested operation covers unsupervised fitting with Euclidean output. It excludes supervised fitting, densMAP, approximate neighbor search and automatic preprocessing. The [paper review](../umap-paper-uses.md) preserves the original evidence. The [UMAP paper](https://arxiv.org/abs/1802.03426) describes the method.
