# Scanpy neighborhood graphs in Java

Build a graph from an explicit cell representation with `scanpy-tools neighbors`. Use [PCA scores](scanpy-pca.md), corrected PCs or a precomputed latent embedding. The command preserves input cell order and uses every supplied axis unless you select a prefix. It does no normalization, integration or PCA.

**Check the representation before clustering.** R020 reports 30 neighbors and cosine distance on 50 PCs in the unintegrated atlas. R043 used 50 neighbors for epithelial cells and 20 for other lineages after reintegration. P094 omitted PC1 for Stereo-seq cells. R020 explicitly states the value of `n_neighbors`. R043 describes counts in prose and leaves the self-counting convention unspecified. Confirm that convention before translating a reported count into K. These decisions apply to different analyses. The [ten study notes](scanpy-neighbors/paper-uses.tsv) link to the full texts, identify the relevant body paragraphs and distinguish named Scanpy calls from workflow descriptions. The tests below use controls. They do not reproduce those cohorts.

## Try a small graph

Save this tab-separated example as `scores.tsv`. Replace `omicsmatic.jar` in both commands with the path to your JAR. Choose fresh output directories.

```text
cell	PC2	PC3
a	0	0
b	1	0
c	4	0
d	5.5	0
e	16	0
```

```sh
java -jar omicsmatic.jar scanpy-tools neighbors --matrix scores.tsv --n-neighbors 3 --export-umap true --out neighbors
java -jar omicsmatic.jar cell-embed --method umap --engine java --nodes neighbors/results/nodes.tsv --graph neighbors/results/graph.tsv --init random --seed 7 --epochs 20 --out layout
```

Cell a selects b and c at distances 1 and 4. Cell c selects d and b. The graph includes a to c and its reverse even though c did not select a. The second command uses the exported weights directly. The five cells illustrate file exchange only.

## Select dimensions and neighbors

- Supply `--matrix` as UTF-8 TSV, optionally gzipped. Use a first column named `cell`, unique nonblank IDs, distinct axis names and finite numbers. For the native PCA command, pass `fit/results/selected-scores.tsv` to retain its exclusions, or `fit/results/scores.tsv` for the full fit.
- `--n-pcs M` selects the first M columns after `cell`. For example, with PC2 and PC3, setting M to 1 keeps PC2. Omit this option for all supplied dimensions.
- `--n-neighbors K` defaults to 15. K includes self. Specify at least 2 and fewer than the number of cells. This command rejects oversize requests so the neighborhood never changes silently.
- `--metric` accepts `euclidean` (default), `cosine` and `manhattan`. Pairwise search uses doubles, retaining only K−1 other cells per row. Time grows quadratically with cell count. Memory grows with cells times the sum of selected dimensions and K. Use the original Scanpy workflow for approximate search or automatic representation selection.

## Interpret the weights

| Method | Calculation |
| --- | --- |
| `--method umap` (default) | Convert the ranked distances to float32, find the first positive offset and fit a bandwidth per cell targeting log₂ K. Combine directional memberships by fuzzy union. Use `--solver newton` (default) with the tested Scanpy 1.13.0 configuration. Use `--solver bisection` for the tested 1.9.1 and 1.10.4 configurations. |
| `--method gauss` | Use the median squared nonself distance in each row as the local variance. Apply the symmetric Gaussian kernel to the union of nearest-neighbor pairs. |
| `--method jaccard` | Use shared nonself neighbors divided by the size of the union. Average the directed graph with its transpose. A one-way edge has half the overlap score. Tested with Scanpy 1.13.0. |

Read `results/distances.tsv` for the K−1 directed nonself distances per cell with one-based rank. Read `results/connectivities.tsv` for the positive weights in both directions. Keep the input roster for isolated cells. The manifest records the matrix hash, selected axes, search settings and edge counts.

With `--export-umap true`, `results/nodes.tsv` preserves the roster and `results/graph.tsv` holds each unordered pair once. Use plain, unpadded cell IDs without quotes, tabs or line breaks. An empty graph cannot support a layout. Check isolates first.

## Warnings and recovery

- **SKIP3** means the input is unavailable. Restore the exact local matrix or leave the analysis skipped.
- **FAIL2** means the calculation failed. Check the header, duplicate IDs, finite coordinates, requested K and M, scale, and output location. For a zero Gaussian bandwidth inspect duplicate profiles before adjusting K. Retry in a new directory.
- **Completed with warnings** requires review of stderr and `WARNINGS.md`. A zero vector has cosine distance one to other cells. Equal distances favor earlier input rows. Explicit zero-distance pairs remain in the distance table. Different libraries can choose other rows at a tie or drop zeros. Near ties can also change with precision. Inspect flagged cells before interpreting clusters.

## Recheck against Scanpy

The [comparison script](../../tools/literature/scanpy_neighbors/check.py) checks identical edge sets, ranks and absolute errors against [Scanpy neighbors](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.neighbors.html). See the [connectivity implementations](https://github.com/scverse/scanpy/blob/1.13.0/src/scanpy/neighbors/_connectivity.py) and [UMAP bandwidth solvers](https://github.com/lmcinnes/umap/blob/release-0.6.1/umap/umap_.py).

Use separate environments for the following Scanpy, scikit-learn and umap-learn triples. See [results and package versions](scanpy-neighbors/RESULTS.json) for the remaining tested versions.

| Scanpy | scikit-learn | umap-learn | Python |
| --- | --- | --- | --- |
| 1.9.1 | 1.3.2 | 0.5.7 | 3.11 |
| 1.10.4 | 1.6.1 | 0.5.12 | 3.11 |
| 1.13.0 | 1.10.0 | 0.6.1 | 3.14 |

```sh
python tools/literature/scanpy_neighbors/check.py --jar omicsmatic.jar --out comparison.json
```

Every environment runs six synthetic panels. The current environment also checks Jaccard weights, an archived 60-cell H5AD and two graphs on the bundled 700-cell PBMC example. The comparison uses the same coordinates for both programs. Absolute tolerances are 2 × 10⁻¹¹ for distances, Gaussian and Jaccard weights and 3 × 10⁻⁵ for UMAP weights.
