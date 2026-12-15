# Original BBKNN graph validation

Both PyPI wheels were executed unmodified. For the direct reference, Scanpy's AnnData interface calls `bbknn.bbknn` on cells with a PCA representation in `obsm` and batch labels in `obs`. The adapter calls the corresponding released matrix function. Version 1.4.1 exposes `bbknn_pca_matrix`. Version 1.5.1 exposes `bbknn.matrix.bbknn`. Both return the directed sparse distances, symmetrized UMAP connectivities, and parameter metadata. The qualified Python environment used Python 3.7.3, SciPy 1.7.3, scikit-learn 1.0.2, UMAP 0.5.3, Annoy 1.17.3, AnnData 0.8.0 and Scanpy 1.9.1. [BBKNN 1.4.1](https://pypi.org/project/bbknn/1.4.1/) · [BBKNN 1.5.1](https://pypi.org/project/bbknn/1.5.1/)

## Release behavior

| Setting | 1.4.1 | 1.5.1 |
| --- | --- | --- |
| Default approximate search | Annoy, angular | Annoy, Euclidean |
| Additional approximate backend | Annoy | PyNNDescent when selected |
| Exact Euclidean, FAISS absent | SciPy cKDTree | SciPy cKDTree |
| Exact `l2`, Manhattan and Chebyshev | scikit-learn KDTree | scikit-learn KDTree |
| Default trim stored by the release | Ten times the number of neighbor slots | Null, although the same default is applied |

Both cKDTree paths call SciPy with the older `n_jobs` keyword. When requesting one neighbor per batch, SciPy squeezes its result to one dimension and both originals raise an index error. Selecting `--approx false --metric l2` uses the original scikit-learn exact search on the same Euclidean geometry. Neighbor ties can resolve differently across backends. The metadata field `n_neighbors` uses the number of stored nonzero distances in the first row plus one. In the repeated-coordinate control it reports four for six requested neighbor slots.

A requested 50 PCs uses every available column if the stored embedding has fewer than 50. The originals finish by writing graphs and their metadata. They do not recalculate or overwrite the supplied PCA coordinates.

## Numerical sources and replay

`upstream_oracle.py` makes a 45-cell, three-batch control with unequal coordinates, and a second control with tied coordinates. It records the original sparse graphs for each successful invocation. For exact searches it also captures the original internal rank arrays to check neighbor order. `verify_graphs.py` compares the packaged graphs, weights, cell order, source-reported parameters and failed cases. It exercises H5AD, shuffled metadata, extra rows, missing and duplicate IDs, and a limited-coordinate read with a nonnumeric value beyond the selected dimension.

`verify_optional.py` checks an isolated FAISS CPU 1.7.4 installation, the fallback when this dependency is absent, and diagnostic behavior. The reference cKDTree environments retain their original dependency set.

`pancreas_oracle.py` and `verify_pancreas.py` use the four-study human pancreas benchmark linked from the Scanpy integration tutorial. The downloaded original contains a stored 50-dimensional representation of 14,693 cells, and uses legacy compound HDF5 records for `obs` and `obsm`. The adapter reads cell IDs, batch labels and coordinates directly from those fields. The study's expression matrix is unnecessary for this graph operation. The modern H5AD checks also read the requested `obsm` and `obs` entries separately. [Scanpy pancreas integration tutorial](https://scanpy.scverse.org/en/stable/tutorials/basics/integrating-data-using-ingest.html)

Both official wheels and the original human dataset were fully read back from their recorded GCS generations. The original graph comparison and reference restoration receipts are kept in the feature recovery directory.

## Recorded comparisons

The packaged source suite returned 47 matching pairs of sparse graphs, plus eight expected input or upstream failures. All 24,274 stored graph weights and their coordinates matched exactly across the successful results. Twelve additional runs covered one- and two-neighbor FAISS, SciPy fallback, wrong versions, timeouts and unavailable embeddings.

The 14,693-cell human pancreas benchmark reproduced both full graphs with zero differences in every combination of edition and default or exact Euclidean mode. Each distance matrix contained 161,623 nonzero entries. The default connectivity matrices contained 200,320 entries in 1.4.1 and 161,656 in 1.5.1. Both exact Euclidean runs produced 156,462. The archived source H5AD and the private graph archive can be restored with the feature receipts.
