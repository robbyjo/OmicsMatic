# Native Rphenograph cell clustering

```sh
java -jar omicsmatic.jar rphenograph cluster --input corrected-cells.tsv \
  --k 40 --seed 1 --out new-clusters
```

Supply one cell per row. The first column holds distinct cell identifiers. Each remaining column holds a finite, quantitative feature with a distinct header. Tab-separated text and gzip-compressed TSV are accepted. The analysis uses the supplied feature scales and input order. For P040 this means supplying the corrected imaging mass cytometry measurements appropriate to the study. The paper reports k = 40 and names Rphenograph 0.1.1. The separately recovered Rphenograph release used as a numerical reference is 0.99.1. [P040 article](https://doi.org/10.1038/s41586-026-10954-1) · [Pinned Rphenograph source](https://github.com/JinmiaoChenLab/Rphenograph/tree/0298487f0ee13aac55eb77d19992f6bd878ba2fc)

## Graph construction and clustering

The Java k-d tree follows the sliding-midpoint split, single-point leaves, Euclidean branch bounds and insertion order of the standard exact search in RANN 2.6.2. It requests k + 1 neighbors and discards the first rank. With coincident points, the discarded row can belong to another cell, so the retained ranks may include the query cell itself. Rows tied at the neighborhood boundary retain the tree's traversal order. Use the same row and feature order when comparing runs. [RANN 2.6.2 source](https://github.com/cran/RANN/tree/2.6.2/src)

For each retained neighbor event, the graph compares the two cells' neighbor sets. An intersection of size p generates weight p / (2k − p) / 2 if p is positive. Reciprocal events become separate undirected edges. A self event produces a loop. Vertices occur in the order of first appearance among source rows followed by target rows. A cell absent from every edge receives NA. [Native coefficient calculation](../../../src/main/java/org/jlinalg/singlecell/RphenographJaccard099.java)

The weighted Louvain step optimizes resolution-one modularity, including parallel edges and loops. It shuffles the vertex order once per graph level using an R-compatible Mersenne Twister stream and the igraph integer shuffle. The default `--igraph-version 2.3.1` swaps two random positions at the beginning of every local pass, including the first. Select `--igraph-version 2.0.3` to reuse the initial ordering through the local passes as in the frozen control bank. Both release profiles preserve the order of random draws. Accepted local moves are followed by graph contraction. The result file reports one-based membership labels in input cell order and the modularity of the final partition evaluated on the original graph. RANN and igraph version, seed, row order, and floating-point differences in near-equal gains can affect assignments. For a direct original-runtime comparison, run `rphenograph cluster-original` with the same input, k and seed. [R igraph 2.3.1 pass ordering](https://github.com/igraph/rigraph/blob/v2.3.1/src/vendor/cigraph/src/community/louvain.c) · [R igraph 2.0.3 multilevel algorithm](https://github.com/igraph/rigraph/blob/v2.0.3/src/vendor/cigraph/src/community/louvain.c) · [R igraph random source](https://github.com/igraph/rigraph/blob/v2.0.3/src/rrandom.c)

| Output | Contents |
| --- | --- |
| `membership.tsv` | Cell and cluster for every input row |
| `neighbors.tsv` | Cell, retained rank starting at 1, and neighbor cell |
| `edges.tsv` | Positive links in event order and igraph undirected endpoint order |
| `summary.json` | Dimensions, fit options, edge and vertex counts, unassigned cells, clusters, Louvain levels and modularity |

For larger cohorts, `--threads N` distributes exact cell queries over a dedicated worker pool. The default is one thread. The pool uses at most the requested count and the CPUs available to Java. Each query retains its complete neighbor ranking, and Louvain runs in its original serial order. The summary records the requested and effective counts.

For larger cohorts, `--tables membership` writes the memberships and summary after computing the same complete graph. The full tables can occupy substantially more space than the cell matrix. Memory depends on the features, cells and retained edges. The exact nearest-neighbor search stores a k-d tree and n × k neighbor indices. In high dimensions, many candidate cells can require explicit distance calculations.

**Warnings and recovery.** Read `WARNINGS.md` for any skipped or failed run. Supply the missing input for exit 3. For exit 2, correct the named column, identifier, nonfinite measurement, or graph setting and retry in a new output directory. Use 2 ≤ k ≤ n − 2. At k = 1 the source drops a matrix dimension. An empty graph has no reportable clustering. If a completed run lists individual unassigned cells, inspect their neighborhood ranks and preserve the missing assignment.

The comparison program checks every retained neighbor, ordered weighted edge, seeded membership and modularity in the frozen control bank. It includes coincident cells, the 150-row iris dataset, a 40-neighbor quantitative feature control, and an empty graph. [Control comparison](../../../tools/literature/rphenograph_native_controls.py)

## Numerical checks

With igraph 2.0.3, Java reproduced all 9,348 retained neighbor ranks, all 9,347 ordered edge events and their weights, and all 282 cell assignments in the three reportable controls. Applying three query threads produced byte-identical ranks, edges and memberships in each case. The square control had no reportable graph and returned exit 2. With igraph 2.3.1, Java matched all 200 assignments in two 100-cell runs. At k = 2, 45 rows remained unassigned and all 67 graph edge events matched the original. The largest modularity difference across both releases was 7.11 × 10⁻¹⁵. [Packaged comparison results](NATIVE-CONTROLS.json)
