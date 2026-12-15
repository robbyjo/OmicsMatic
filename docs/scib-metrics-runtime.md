# Running scib-metrics 0.3.3 and 0.5.0

The `scib-metrics original` command runs the released Python `Benchmarker` for integration-quality comparisons. It uses cell-by-component coordinate arrays stored in `.obsm` and batch and biological identifiers from `.obs`. Each embedding must have a distinct name and the same cell order as the H5AD observation axis. A saved graph alone does not supply the coordinates required by this package. [Original release](https://pypi.org/project/scib-metrics/0.3.3/)

## Install the CPU runtime

The following 0.3.3 Linux environment was used for verification with Python 3.10.14. Each worker checks all 25 Python source files in the installed scib-metrics package against the official wheel. Choose this environment’s Python with `--python` or `SCIB_METRICS_PYTHON`.

```sh
python3.10 -m venv scib-033
. scib-033/bin/activate
python -m pip install 'pip==24.3.1' 'setuptools==70.3.0' 'wheel==0.45.1'
python -m pip install 'scib-metrics==0.3.3' 'numpy==1.24.4' 'pandas==1.5.3' \
  'scipy==1.10.1' 'jax==0.4.7' 'chex==0.1.7' 'scanpy==1.9.3' \
  'anndata==0.8.0' 'scikit-learn==1.2.2' 'matplotlib==3.7.5' \
  'numba==0.57.1' 'umap-learn==0.5.3' 'pynndescent==0.5.10' \
  'plottable==0.1.5' 'h5py==3.10.0' 'igraph==0.10.8' \
  'leidenalg==0.10.2' 'statsmodels==0.14.1' 'ml-dtypes==0.2.0' 'dm-tree==0.1.8' \
  'https://storage.googleapis.com/jax-releases/nocuda/jaxlib-0.4.7-cp310-cp310-manylinux2014_x86_64.whl'
python -c 'import scib_metrics; from scib_metrics.benchmark import Benchmarker; print(scib_metrics.__version__)'
```

The linked jaxlib wheel is for Linux x86-64 with Python 3.10. The tested CPU environment uses JAX/JAXLIB 0.4.7. JAX/JAXLIB 0.4.23 raises a non-hashable static argument error in this release’s categorical PCR. When that error appears, use the matched 0.4.7 versions above and retry in a new directory. [JAX's archived wheels](https://storage.googleapis.com/jax-releases/jax_releases.html)

For the 0.5.0 ArchMap comparison, create a separate environment and use the same pins except for `scib-metrics==0.5.0`, `jax[cpu]==0.4.23`, `chex==0.1.85` and `ml-dtypes==0.5.4`; omit the 0.4.7 jaxlib wheel. Official 0.5.0 computes the category count as a Python integer, so the 0.3.3 categorical PCR error does not apply to that release. [Original 0.5.0 release](https://pypi.org/project/scib-metrics/0.5.0/)

## Run a benchmark

```sh
java -jar omicsmatic.jar scib-metrics original --edition 0.3.3 \
  --h5ad integrations.h5ad --embeddings X_pca,X_scVI,X_harmony \
  --batch-col donor --label-col cell_type --pre-embedding X_pca \
  --n-jobs 1 --python /path/to/scib-033/bin/python --out new-results
```

Supply `--pre-embedding` to use an existing baseline and load only the chosen metadata and embeddings. Without it, the original release computes PCA from `.X` with all variables, even when an existing embedding is called `X_pca`. Use `--timeout-seconds` to give larger analyses more time. An out-of-memory exit or failed metric leaves a failed status and a diagnostic in `scib-metrics.log`. A missing runtime, dependency or input produces a skip status with instructions to restore it. Runs retain their warnings in `WARNINGS.md`.

The standard profile runs the original default metric collection. A custom subset can be supplied, for example `--metrics silhouette_label,graph_connectivity`. Available biological measures are `isolated_labels`, `nmi_ari_cluster_labels_kmeans`, `nmi_ari_cluster_labels_leiden`, `silhouette_label` and `clisi_knn`. Batch measures are `silhouette_batch`, `ilisi_knn`, `kbet_per_label`, `graph_connectivity` and `pcr_comparison`. The original preparation computes the 15-, 50- and 90-neighbor graphs even when a subset of metrics is requested. AnnData 0.8 may cast a float64 input embedding to float32 during benchmark preparation. `embedding-sizes.tsv` records the input and scoring dtypes and cell counts separately.

`scores-raw.tsv` contains original metric scores, the two family means and their composite. `scores-scaled.tsv` min–max scales each metric over the supplied embeddings before averaging. A finite constant column scales to zero. The standard composite is 0.6 × biological conservation + 0.4 × batch correction. The final `Metric Type` row identifies each column's family. If only one family is requested, the adapter exports its measured scores and mean and marks the missing composite in the run warnings. The package cannot calculate its published two-family composite in that case.

## Study profiles

`--profile r020` selects the neural-organoid atlas script's 12 embedding names, `batch`, `snapseed_pca_unintegrated_level_123` and baseline `X_pca_unintegrated`. Its eight enabled functions yield nine score columns, including separate Leiden ARI and NMI. The study used all available workers; `--n-jobs` can override that setting. The profile retains the first instance of a coordinate tuple in each embedding and intersects those cell IDs across all supplied embeddings. If rows were removed, the authors' set iteration determines their new order. `--hash-seed` sets the worker's Python hash seed before startup (default 0). The study script does not report that seed. Upstream searches Leiden resolutions using the unseeded igraph RNG. Leiden NMI/ARI and aggregate scores can vary on repeated runs even after fixing the Python hash seed. Supply `--leiden-seed 27` to set the igraph RNG for a reproducible comparison. The authors did not report this setting. After preparation, a method with variable nonzero neighbor counts is restricted to cells having exactly 89 stored entries in its 90-neighbor distance rows. The script slices the prepared graph at this point. `embedding-sizes.tsv` reports observations at each stage. Supplying a subset of the 12 embeddings changes the earlier intersection and the set used for score scaling. [Authors' benchmark script](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/integration_evaluation/metrics_script.py)

R046’s released notebook supplied `Unintegrated,scVI,BBKNN,Harmony`, donor field `donorID_unified`, label field `level_3_annot` and `n_jobs=4`, with the default metrics and PCA preparation. Its BBKNN-labelled input was an embedding table. The paper separately cites scIB 1.1.4. The notebook does not establish the edition of the scib-metrics distribution. Running this command on those settings uses 0.3.3 as an explicit comparison version. [Authors' notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/1_QC_and_integration/2_Integration_benchmarking/03_scIB_fullrun.ipynb)

ArchMap reports scib-metrics 0.5.0. Use `--edition 0.5.0 --profile standard` and select the study's supplied embeddings, batch and biological label in the H5AD. The 0.5.0 release constructs `NeighborsResults` objects for 15, 50 and 90 neighbors, and its metrics use those objects. Each edition executes its own original graph and metric implementation.
