# PhenoGraph clustering and comparison

[R008](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513832/) uses PhenoGraph 1.5.7 for spatial cell phenotyping. The [authors’ notebook](https://github.com/tznaung/NSCLC_SpatialOmics/blob/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts/PCF_Celltyping.ipynb) uses a Louvain sweep and two separate Leiden fits. This command takes prepared PCs and preserves cell order. The [Python package](https://pypi.org/project/PhenoGraph/1.5.7/) differs from the Rphenograph workflow for P040. Follow the [verification guide](literature/phenograph/README.md) to build the tested environment.

**SKIP3** indicates a missing file, interpreter, library, or Louvain executable. Restore it and check the environment. **FAIL2** indicates invalid input or an execution error. Correct the reported issue and rerun with a fresh output path. Inspect `analysis-status.json`, `manifest.yaml`, `WARNINGS.md` when present, and `engine.log` for completed clustering runs.

## Prepare the input

Use a UTF-8 tab-separated table with a unique `cell` identifier and consecutive numeric columns `PC1`, `PC2`, and so on. Supply finite PC scores, with more cells than the largest k of the chosen preset. Exclude metadata columns. Review duplicate coordinates since ties may affect nearest neighbors.

The notebook stores Harmony-corrected scores in `X_pca` before clustering. [Scanpy’s wrapper](https://github.com/scverse/scanpy/blob/1.9.8/scanpy/external/tl/_phenograph.py) passes this matrix through to PhenoGraph. Export the appropriate corrected matrix for each analysis. The CD4 run requires its own selection, normalization, PCA and Harmony correction. Using a subset of the whole-tissue PC rows changes the analysis.

## Cluster and compare

```sh
java -jar omicsmatic-0.4.1.jar phenograph cluster --preset sweep --pcs all.tsv --python /path/to/python --out sweep
java -jar omicsmatic-0.4.1.jar phenograph cluster --preset broad --pcs all.tsv --python /path/to/python --out broad
java -jar omicsmatic-0.4.1.jar phenograph cluster --preset cd4 --pcs cd4.tsv --python /path/to/python --out cd4
java -jar omicsmatic-0.4.1.jar phenograph compare --assignments sweep/assignments.tsv --out agreement
```

| Preset | PhenoGraph settings | Purpose |
|---|---|---|
| [sweep](https://github.com/tznaung/NSCLC_SpatialOmics/blob/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts/PCF_Celltyping.ipynb#L927-L938) | Louvain, k from 10 through 100 in steps of 5 | Check stability across the 19 choices of neighborhood size |
| [broad](https://github.com/tznaung/NSCLC_SpatialOmics/blob/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts/PCF_Celltyping.ipynb#L1018-L1021) | Leiden, k = 15, resolution = 0.2 | Fit broad clusters |
| cd4 | Leiden, k = 60, resolution = 0.08 | Subcluster the separately prepared CD4 population |

PhenoGraph constructs its own nearest-neighbor graph, computes Jaccard weights and runs community detection. The isolated worker requests one job and caps the final size-sort pool at one worker. The notebook used parallel workers. The default overall timeout is 7,200 seconds. For large cohorts set `--timeout SECONDS` according to the available resources. The sweep needs the platform-specific Louvain tools from the original distribution. It uses random restarts and has no seed setting. For Leiden, the notebook leaves the seed unset. Use an optional nonnegative integer `--seed` to make repeated runs easier to compare.

## Interpret output

- `assignments.tsv` gives integer labels by cell and k. PhenoGraph 1.5.7 relabels clusters of at most ten cells as −1. Review outliers and expression markers before making cell-type annotations. Cluster IDs can change between fits.
- `runs.tsv` includes undirected connected components, stored lower-triangle edge counts, the package’s Q statistic, cluster counts excluding outliers and the outlier count. Compare Q within the same algorithm and settings. Use `--graphs yes` to save each lower triangle in SciPy sparse NPZ format, indexed in the original cell order. Budget space for 19 large graphs in a sweep.
- `adjusted-rand.tsv` compares partitions for every pair of settings. Java computes the matrix both during the sweep and independently with `compare`. As in the notebook’s call to scikit-learn, −1 counts as a shared label. A score of 1 indicates the same partition up to label permutations. Chance-corrected scores can be negative. The standalone input permits two or more integer label columns in addition to `cell` and reserves the header `setting`.
- `runtime.tsv` records package versions, PhenoGraph code hashes and, for a sweep, the Louvain binaries’ hashes. The software does not select a best k, perform marker-based annotation or reproduce clinical conclusions.
