# GPU neighbor search and clustering for R020

[The human neural organoid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) uses two distinct graphs. The first projects query cells onto a reference. The second groups organoid cells before hierarchical annotation. Both commands run exhaustive neighbor search on an OpenCL GPU from Java. The [authors’ matching code](https://github.com/devsystemslab/HNOCA-tools/blob/fe38c52cf02f123efd6cb4ec13a8174979d9c1de/hnoca/map/wknn.py) calls cuML on a supported GPU system. Their [analysis notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/02_preprocessing_and_integration.ipynb) gives the RSS coordinates, metric and resolution.

**Execution limits.** No RAPIDS runtime is bundled or required. The native GPU kernel covers neighbor selection. UMAP and Leiden run on CPU for the clustering command. Neither original cuML execution nor GPU Leiden was verified. RAPIDS documents [Windows support through WSL2](https://docs.rapids.ai/install/). The independent OpenCL path works on the tested Windows computer without WSL.

**Check the exit code before interpreting the tables.** Missing input files, a missing OpenCL device or absent clustering dependencies give `SKIP3`. Install a compatible GPU driver or the Python requirements where permitted, restore the named file, or skip this run. For `FAIL2` check the reported option, feature order, labels, finite values and device memory in `WARNINGS.md`. Retry in a new directory. Read `analysis-status.json` and `manifest.yaml` even on success.

## Input and compute requirements

Use tab-separated UTF-8 tables. Put a unique cell identifier in the first column named `id` or `cell`, then one finite numeric component per column. Use unique column names. Keep embeddings in the same coordinate basis and units. Do not include row numbers, grouping variables or annotations as coordinates. The command consumes prepared embeddings and does no harmonization.

A GPU with OpenCL 1.2, FP64 and support for workgroups of 128 is required. `--device 0` selects the first GPU in OpenCL platform order. The manifest records the name and driver. The search loads the whole reference onto the GPU in coordinate-major order (eight bytes per coordinate) and processes up to 2,048 queries and 8,192 references per launch. Each workgroup keeps its best 128 candidates. CPU memory also needs space for the coordinate tables, IDs and 100 integer indices per reference in the matching workflow. Time grows quadratically for a self search. Check wall time and storage on representative subsets before launching a large atlas. Avoid splitting a common reference across separate runs because that would change the neighborhoods.

## Project onto the reference

```text
java -jar omicsmatic.jar gpu-atlas map --reference reference.tsv --query query.tsv --out mapped
java -jar omicsmatic.jar gpu-atlas map --reference reference.tsv --query query.tsv --labels pairs.tsv --order labels.txt --out scored
java -jar omicsmatic.jar gpu-atlas map --mapping scpoli-map-directory --out rescored
```

Supply at least 100 reference rows. Feature names and order must match the query. For label transfer, put one id and label per line in `pairs.tsv` with no header, in reference order. Supply one unique category per line in `labels.txt`. The third example takes `reference-sampled.tsv`, `query-sampled.tsv`, `reference-labels.tsv` and `labels.txt` from [scpoli map](scpoli.md). It recomputes neighbors on the saved projections.

Each row of `reference-neighbors.tsv` or `query-neighbors.tsv` contains 100 zero-based reference indices in distance order. The matching `*-ids.txt` files define row order. The `*-distances.tsv` files contain Euclidean distances. The reference search includes the cell itself first. Equal distances then sort by reference row index. Cutoff ties produce a warning. Single-precision search, approximate methods and other tie policies can produce different neighborhoods.

For each query edge, `query-weights.tsv` reports the squared Jaccard similarity of the query and reference cells’ respective 100-neighbor sets. When labels are available, `scores.tsv` gives nonzero sums of edge weights per label, without normalization. `predictions.tsv` gives the maximum, with ties flagged and resolved in supplied category order.

## Cluster in reference similarity space

Use 20 principal components of the scaled Spearman reference similarities (RSS) as in the notebook. Supply at least 30 cells. Zero-length vectors have undefined cosine similarity and are rejected. Create a private environment (tested with CPython 3.13) and install [the pinned dependencies](gpu-atlas/requirements.txt).

```text
python -m pip install -r docs/literature/gpu-atlas/requirements.txt
java -jar omicsmatic.jar gpu-atlas cluster --input rss-pcs.tsv --python ABSOLUTE_PYTHON_PATH --out clusters
```

The GPU computes 30 cosine neighbors including self. The command writes their zero-based indices and distances in the reference tables. UMAP converts the precomputed graph to fuzzy connectivities using local connectivity 1 and set operation mix ratio 1. The sparse matrix is stored in SciPy format as `connectivities.npz`. Weighted directed Leiden uses the RB configuration partition, resolution 80, seed 0 and convergence mode. These choices follow [Scanpy's graph](https://github.com/scverse/scanpy/blob/1.9.8/scanpy/neighbors/__init__.py) and [clustering](https://github.com/scverse/scanpy/blob/1.9.8/scanpy/tools/_leiden.py) interfaces. The notebook does not specify the exact GPU software versions. Use `--timeout-seconds` to change the 3,600-second clustering limit. Review `clustering.log` and `clusters.tsv`. Cluster numbers have no ordinal or cell-type meaning.

## Verification

In the same environment, install `scanpy==1.11.5` for comparison. Save [wknn.py](https://raw.githubusercontent.com/devsystemslab/HNOCA-tools/fe38c52cf02f123efd6cb4ec13a8174979d9c1de/hnoca/map/wknn.py) in SOURCE. The verifier checks its digest and streams the [published 396 × 5 sample embedding](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/organoids_scpoli_herarchical123_sample_embedding.h5ad) into memory with SHA-256 verification.

```text
python docs/literature/gpu-atlas/verify.py --java JAVA_PATH --jar omicsmatic.jar --source SOURCE --out comparison.json
```

The split of 277 reference and 119 query vectors and their four labels are test choices. Independent SciPy distances and the original HNOCA weighting functions check all 39,600 neighbor indices, 11,900 weights, 476 scores and 119 assignments. A separate cKDTree comparison spans both GPU tile boundaries. Scanpy independently recomputes all connectivities and the partition for 4,864 synthetic cells. The verifier compares groups up to permutation of labels. Scanpy warns about a future default Leiden backend change. The comparison explicitly selects leidenalg. No original single-cell assignments or biological conclusions were reproduced.
