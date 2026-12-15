# BBKNN batch-balanced neighbour graphs

BBKNN constructs a graph from a cell embedding and a batch label per cell. For each query cell, it selects neighbours within each batch, combines those candidates, and computes UMAP connectivity weights. Use the graph for downstream analyses such as clustering or visualization. The original releases retain the supplied coordinates. [BBKNN](https://github.com/Teichlab/bbknn) · [BBKNN paper](https://doi.org/10.1093/bioinformatics/btz625)

## Run the original release

The following example follows the human gut atlas notebook’s choice of one neighbour per donor. Use the PCA coordinates and donor labels for the exact cell selection of interest. The input H5AD supplies the representation from `obsm` and the batch from `obs`.

```text
java -jar omicsmatic.jar bbknn original --edition 1.4.1 --python /path/to/bbknn-1.4.1/bin/python --h5ad atlas.h5ad --use-rep X_pca --batch-col donorID_unified --neighbors-within-batch 1 --n-pcs 30 --out gut-graph
```

Use the Python interpreter for the requested upstream release. Pass `--python` or set `BBKNN_PYTHON`. The two editions use different defaults.

| Setting | BBKNN 1.4.1 | BBKNN 1.5.1 |
| --- | --- | --- |
| Default search | Annoy | Annoy |
| Default metric | Angular | Euclidean |
| Neighbours per batch | 3 | 3 |
| Maximum leading components | 50 | 50 |
| Annoy trees | 10 | 10 |
| Default connectivity trim | 10 times the total candidate count per cell | Same |

Specify `--n-trees` for the Annoy tree count. In 1.5.1, `--approx true --use-annoy false` selects PyNNDescent when the upstream requirements are met. Its controls include `--pynndescent-n-neighbors` and `--pynndescent-random-state`. To request upstream exact search, use `--approx false`. For exact Euclidean geometry with one neighbour per batch, `--metric l2 --use-faiss false` selects scikit-learn’s KDTree. The historical SciPy cKDTree branch can fail on the shape returned for one neighbour. The original command reports backend and version details in `runtime.json`. [Release 1.4.1](https://pypi.org/project/bbknn/1.4.1/) · [Release 1.5.1](https://pypi.org/project/bbknn/1.5.1/)

The [runtime installation guide](bbknn-runtime.md) lists the two tested environments and backend checks. The [comparison scripts](literature/bbknn/UPSTREAM-VALIDATION.md) describe validation against the original AnnData interface.

## How the two atlases used BBKNN

The human gut atlas notebook ran BBKNN 1.4.1 on 30 principal components, requesting one neighbour per donor. A subsequent cell assigned the PCA representation to the coordinate field labelled BBKNN for export. The downstream benchmark loaded coordinates, and the ten cells shown in both saved previews had different values. The notebooks support attributing the graph construction to BBKNN. They do not establish which coordinate values produced the historical benchmark score. [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1)

The human skeletal atlas reports using BBKNN 1.5.1 after latent semantic indexing of chromatin-accessibility data, with anatomical region and donor as batch factors. The two released H5AD files checked here store graphs associated with other representations. The original graph and the precise encoding of the two batch factors remain unresolved. [Skeletal atlas](https://doi.org/10.1038/s41586-024-08189-z)

## Run native Java exact search

```text
java -jar omicsmatic.jar bbknn exact --edition 1.5.1 --embedding lsi.tsv.gz --metadata cells.tsv --cell-col barcode --batch-col donor --neighbors-within-batch 3 --n-pcs 30 --metric euclidean --out exact-graph
```

In the embedding TSV, the first field contains the unique cell ID. The remaining headers name the coordinate columns. The metadata TSV contains the corresponding IDs and batch labels and can be in a different order. Pass the same pair of TSVs to `bbknn original` when you want to compare versions and search backends on identical coordinates. A cell needs a batch label, and each batch needs at least as many cells as the requested neighbour count.

The native implementation builds one KD-tree per batch. It supports Euclidean (`euclidean`, `l2`, or `minkowski` with p=2), Manhattan (`manhattan` or `l1`), and Chebyshev distances. Equal-distance candidates are selected deterministically by input row. Upstream backends can break ties differently. Exact search can approach quadratic time on high-dimensional or extensively tied data. The original Annoy workflow is available for atlas-scale approximate search.

| Output | Interpretation |
| --- | --- |
| `cells.tsv` | Cell IDs and batch labels in graph order. |
| `distances.mtx` | Directed cell-by-cell distances. Matrix Market coordinates are one-based, and absent entries denote missing edges. Zero distances are omitted. |
| `connectivities.mtx` | Symmetric weighted cell-by-cell graph after fuzzy-set combination and trimming. Distinct cells at identical coordinates can be connected here. |
| `neighbors.tsv` | With native `--write-neighbors true`, ranked candidates before constructing the sparse graphs. Includes self candidates and zero distances. |

Use `--trim 0` to retain the untrimmed connectivity graph. Trimming applies to connectivity weights and retains reciprocal edges that pass each endpoint’s cutoff. Tied weights can leave more neighbours than the requested limit. `--set-op-mix-ratio` and `--local-connectivity` control the fuzzy graph construction. Both default to one.

## Warnings and failed runs

**Exit 3** identifies a missing input or upstream runtime. Restore the named file, or select a compatible interpreter containing the requested BBKNN release and backend dependencies. **Exit 2** identifies an invalid input or failed graph calculation. Check the diagnostic for missing labels, insufficient cells in a batch, an unsupported option, or a backend error. Read `WARNINGS.md` and `analysis-status.json`, then choose a fresh output directory. Native exact search runs without Python.
