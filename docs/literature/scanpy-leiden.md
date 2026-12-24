# Weighted Leiden clustering in Java

Use `cell-embed --method leiden --engine java` to find communities on an explicit undirected graph. It can also build the existing cell-embed Gaussian graph from supplied principal components. No Python installation is needed for either Java path.

**For a published leidenalg replay, use the [original Python adapter](../community-clustering.md).** The two optimizers can return different memberships and select different resolutions, including at identical seeds. On the 700-cell blood control, the Java sweep stopped at 0.0001 and leidenalg at 0.001 in each of five paired runs. The comparison below records the disagreement.

## Cluster an exported Scanpy graph

Replace `omicsmatic.jar` with your JAR path. Use fresh output folders. This example expects at least 16 rows in [selected-scores.tsv](scanpy-pca.md). If the analysis used an integrated representation, supply those coordinates instead.

```sh
java -jar omicsmatic.jar scanpy-tools neighbors --matrix fit/results/selected-scores.tsv --n-neighbors 15 --export-umap true --out neighbors
java -jar omicsmatic.jar cell-embed --method leiden --engine java --nodes neighbors/results/nodes.tsv --graph neighbors/results/graph.tsv --resolution 1 --seed 17 --out clusters
```

The [neighbor command](scanpy-neighbors.md) writes each undirected pair once in `graph.tsv`. The two-direction `connectivities.tsv` is unsuitable for this input. Converting a symmetric matrix to two copies of every edge changes the Constant Potts Model (CPM) penalty relative to edge weights.

## Check a small graph by hand

Save the following tab-separated tables as `nodes.tsv` and `edges.tsv`. The last observation has no edges.

```text
obs_id
A
B
C
D
E
F
G
```

```text
source	target	weight
A	B	1
A	C	1
B	C	1
C	D	0.5
D	E	1
D	F	1
E	F	1
```

```sh
java -jar omicsmatic.jar cell-embed --method leiden --engine java --nodes nodes.tsv --graph edges.tsv --objective rb --resolution 1 --seed 17 --out rb
java -jar omicsmatic.jar cell-embed --method leiden --engine java --nodes nodes.tsv --graph edges.tsv --objective cpm --resolution-sweep 0.01,0.5,2 --split-ratio 2 --seed 17 --out sweep
```

The RB result groups A–C, D–F and G. Its raw quality is 5.5 and its normalized quality is 11/26. In the CPM example the initial size ratio is 6/1. The next is 3/3, strictly below 2, so the run selects 0.5. The raw quality is 6 and normalized quality is 5/26.

## Inputs and controls

- Supply an `obs_id` node table and a `source, target, weight` edge table in the column order shown. Use unique, nonblank IDs, known endpoints and positive finite weights. List isolated nodes explicitly. Self-loops and repeated unordered pairs are errors. The supplied graph path accepts 2–100,000 nodes and up to 1,000,000 edges. Each input file is limited to 128 MiB.
- Alternatively supply `--matrix` with `obs_id` then finite coordinates. Here `--neighbors` counts **other cells** and defaults to 15. Choose 2–200 and fewer than the row count. In this mode the graph takes the union of directed exact Euclidean neighbors. Edge weights are exp(−d²/(2s²)) with s the median positive directed distance, or 1 if all distances are zero. Ties favor earlier rows. For Scanpy fuzzy weights, use the explicit export above. Large inputs beyond 200 million feature comparisons or 2 million directed neighbor entries need a prepared graph.
- `--objective rb` is the default. Use `--objective cpm` for a size-based penalty. `--resolution` defaults to 1 and accepts positive finite values. The graph construction, weight scale and objective determine what a resolution means.
- `--seed` defaults to 1. `--iterations` defaults to 2 complete passes. Choose 1–1000 or −1 to run until a full pass preserves membership, with a 1,000-pass safety limit. `--beta` sets refinement randomness and defaults to 0.01. Smaller positive beta favors larger gains.
- For a warm CPM sweep, supply a graph, an increasing comma-separated grid and a positive cutoff. Start from singletons, then carry memberships and the random stream between settings. Stop at the first split with two or more clusters and a largest-to-second-largest size ratio strictly below the cutoff. This follows the [atlas authors’ selection rule](https://github.com/MacoskoLab/brain-atlas/blob/c478f73b5dc6e222275c4671e232f9ae1a6abab0/clustering/src/brain_atlas/leiden.py). It does not perform the atlas’s recursive subclustering or marker review.

## Outputs and interpretation

Read `results.tsv` in input order. The largest cluster is 0 and ties use the earliest input row. `graph.tsv` preserves canonical edge weights. `quality.tsv` records the objective, resolution, raw and normalized scores, cluster count and number of passes. For a sweep, review every attempt in `sweep.tsv` and `sweep-memberships.tsv`. `manifest.yaml` records input hashes and settings.

The [Leiden algorithm](https://doi.org/10.1038/s41598-019-41695-z) moves individual nodes, refines communities by sampling eligible nondecreasing merges, and contracts the refined graph with the previous communities as its starting partition. The Java implementation splits disconnected components and retains original node masses during contraction. A stable partition can be a local optimum.

For total edge weight m and resolution γ, let L, K and n denote each community’s internal edge weight counted once, sum of node strengths and node count. The [leidenalg quality conventions](https://leidenalg.readthedocs.io/en/stable/reference.html) for a simple graph are as follows.

| Objective | Raw quality, summed across communities | Normalized quality for this command |
| --- | --- | --- |
| RB configuration | 2L − γK²/(2m) | raw / (2m) |
| CPM | 2L − γn(n−1) | (raw − γN) / (2m), for total node count N |

Compare scores only for the same graph, objective and resolution. Changing resolution changes the objective itself.

## Warnings and required actions

- **SKIP3** indicates a missing file. Restore the named input or keep the analysis skipped.
- **FAIL2** means no selected result is available. Check IDs, weight ranges, duplicate edges, options and the output path. On grid exhaustion inspect the two sweep tables and report the failed selection or retry a justified grid in a new folder. Equality with the cutoff is insufficient.
- **Completed with warnings** calls for inspection of `WARNINGS.md`. Check isolated nodes and ties. Compare seeds and try `--iterations -1` when the last pass changed membership. A different random engine or graph representation can change the first qualifying split.

## Evidence and reproduction

The [study crosswalk](scanpy-leiden/paper-uses.tsv) records 65 paragraph references across 23 human studies. It covers 21 of the 24 papers with a frozen Leiden label and two further explicit uses, R043 and R045. The frozen catalog also covers animal analyses in P009, P015 and P062. [Revision 2](catalog-20261224-r2/README.md) indexes both additional observations, bringing the total to 26 Leiden papers. The crosswalk’s original label flags refer to the first edition. Settings apply to individual analyses. For example, R043 screened resolutions from 0.1 to 1.5 after reintegration and selected different values for different lineages.

The [comparison script](../../tools/literature/scanpy_leiden/check.py) uses four analytical graphs and the [pinned 700-cell PBMC graph](https://raw.githubusercontent.com/scverse/scanpy/2e98705347ea484c36caa9ba10de1987b09081bf/scanpy/datasets/10x_pbmc68k_reduced.h5ad) with 4,996 edges. Save the latter as `pbmc.h5ad`. The script checks its SHA-256. Use a separate Python 3.12 environment with leidenalg 0.12.0, igraph 1.0.0, numpy 2.5.5, scipy 1.18.1 and h5py 3.16.0. The packaged Java command needs none of these dependencies.

```sh
python tools/literature/scanpy_leiden/check.py --jar omicsmatic.jar --pbmc pbmc.h5ad --seed 17 --out comparison-17.json
```

Repeat with seeds 0, 1, 7 and 42, choosing a fresh report file each time. See the [per-seed results](scanpy-leiden/RESULTS.json). All four analytical partitions agreed up to label permutations at all five seeds. On PBMC the adjusted Rand index ranged from 0.888 to 0.988 for RB at 1 and 0.815 to 1.000 for CPM at 0.01. The independent score check evaluates **the same assignments** in both implementations. Agreement on this calculation does not imply identical clustering. The comparisons do not refit the paper cohorts.
