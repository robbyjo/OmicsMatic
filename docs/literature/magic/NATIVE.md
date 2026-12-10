# Native MAGIC expression imputation

`magic impute` diffuses measured gene expression across a graph of similar cells. Input is a dense tab-separated matrix with one cell per row, a unique `cell` identifier first, and one numeric column per gene. Supply expression on the scale used for the analysis. Library-size normalization and other transformations belong before this step. MAGIC preserves the measurement scale in exact mode. [MAGIC 3.0.0 source](https://github.com/KrishnaswamyLab/MAGIC/tree/136169cf46e862a37ed02ef45515a733dd4af56f) · [van Dijk et al., Cell (2018)](https://doi.org/10.1016/j.cell.2018.05.061)

```sh
omicsmatic magic impute --expression normalized.tsv --genes selected-genes.txt \
    --knn 5 --knn-max 15 --decay 1 --t 3 --n-pca 100 --seed 37 \
    --export-graph true --out imputed

omicsmatic magic impute --expression normalized.tsv --graph imputed/graph.tsv \
    --genes selected-genes.txt --t 5 --out same-graph-five-steps
```

`imputed.tsv` retains input cell order. A gene selection contains one exact name per line without a header. Output columns follow expression-matrix order. Duplicate names in the selection count once. The command reports missing names and fails if the selection has no matches. `graph.tsv` contains `cell`, `neighbor`, the symmetric `affinity` and the row-normalized `transition` for each nonzero edge. Its rows and columns include directed entries for both ends of a connection.

## Graph construction

Dense Euclidean neighborhoods use all input genes. If `--n-pca` is below both matrix dimensions, Java centers each gene and uses the project's NumPy-seeded randomized PCA. The graph uses the centered expression projected onto the fitted loading vectors. The default rank is 100 and the default seed is 0. Use `--n-pca none` for ambient coordinates. To use an existing embedding, supply `--coordinates` in a second table containing the same cell IDs and named coordinate columns. Java aligns its rows to expression by ID. This also lets a sparse-matrix workflow supply the upstream uncentered truncated-SVD coordinates.

For `--knn k`, the local width is the distance to the k-th nonself neighbor when all coordinates are distinct. The neighborhood query includes the cell itself. For distance d, bandwidth b and decay α the directed affinity is exp(−(d/b)ᵅ). Values below 0.0001 drop out before the two directions are averaged. The ordinary cap is `--knn-max 3k`, with one further slot for self. Wider caps follow graphtools' expanding search, including its fallback to a radius query on remaining long-tailed rows. `--decay none` forms a binary k-nearest-neighbor graph. Each row of the averaged kernel is divided by its sum. [graphtools 2.1.0 neighbor search](https://github.com/KrishnaswamyLab/graphtools/blob/785c0c10a3cbfb8a845b94bede8cc387a44e96c1/graphtools/graphs.py) · [Diffusion operator](https://github.com/KrishnaswamyLab/graphtools/blob/785c0c10a3cbfb8a845b94bede8cc387a44e96c1/graphtools/base.py)

The default `--bandwidth-precision float32` matches graphtools 2.1.0 with its optional Numba bandwidth implementation enabled. `float64` matches the fallback in the same release, including its machine-epsilon lower bound. Both modes use double-precision distances, affinities and diffusion. Exact duplicates may have zero local width in the accelerated release. Zero-distance entries then receive weight one and points at positive distance receive zero.

The native exact neighbor search reports ties spanning an active cutoff. Neighbor identities can then depend on the tree implementation and input order. To reproduce an upstream tie choice, pass its exported `--graph` and the same expression matrix. The reader checks cell IDs, edge uniqueness, symmetry, positive degrees and agreement between every transition and its normalized affinity.

## Diffusion and output scale

The default `--solver exact` multiplies the sparse transition matrix into the expression matrix `--t` times. With a fixed graph and selected genes, each output is a weighted average of measured expression for that gene. Large expression matrices can reduce the diffusion workload by selecting genes after graph construction. The input reader still holds the dense input matrix in memory.

`--solver approximate` diffuses the graph PCA scores, projects back through their loadings and adds gene means. Negative reconstructed values are retained. As in a fresh original `fit_transform` call, a named subset shorter than the graph dimension switches to exact diffusion. `--coordinates` and `--graph` operate on the original expression in exact mode. Use `magic impute-original --h5ad FILE` for a sparse AnnData measurement matrix and `magic impute-original --t auto` for upstream Procrustes-based time selection. [Original fit, gene selection and diffusion](https://github.com/KrishnaswamyLab/MAGIC/blob/136169cf46e862a37ed02ef45515a733dd4af56f/python/magic/magic.py)

The direct numerical controls use the measured 80-cell, 230-gene normalized PBMC example in SeuratObject and the 500 × 197 numeric fixture included with MAGIC 3.0.0. Separate controls cover weighted and binary kernels, thresholding, coincident samples, exact and approximate expression, gene subsets, independent coordinates, both bandwidth precisions and reuse of the original graph. [Original reference driver](../../../tools/literature/magic/native_reference.py) · [Packaged comparison](../../../tools/literature/magic/native_qualify.py)

The final distribution compared 505,032 expression values and 274,788 graph entries across 16 cases. Thirteen cases matched every edge and met the numerical tolerances. Across seven PBMC configurations, the largest absolute expression difference was 1.09 × 10⁻⁸. Approximate diffusion retained the same 1,059 negative estimates as Python. [Native numerical results](NATIVE-QUALIFICATION.json)

Three cases triggered the cutoff-tie warning. The release example has 500 cells and 490 distinct expression profiles. Under the defaults, the two implementations chose different individual edges at ties and the largest expression difference was 0.0184. With a larger neighbor cap it was 0.00153. Both graphs connected the same pairs of distinct profiles. In a separate stress test with coincident coordinates and different expression measurements, the largest difference was 2.83. Passing each original graph to Java reproduced its corresponding expression values within 2.23 × 10⁻¹⁶ across these three cases. [Case results and edge comparisons](NATIVE-QUALIFICATION.json)
