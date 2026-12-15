# Running the original milopy packages

The `milopy original` command uses a saved Scanpy neighbor graph. The H5AD must contain cell IDs, the sparse graph and distances, and the coordinates used to refine neighborhood centers. For counts it also needs a sample ID per cell. Differential abundance requires sample-level covariates and independent biological replicates. The command writes the original membership, counts and edgeR results in tabular or Matrix Market form.

## Original releases

| Edition | Official Git commit | Installed version fields |
| --- | --- | --- |
| 0.0.999 | [876df3f](https://github.com/emdann/milopy/tree/876df3f97f0784a39f887f2df9d811a3cfdb2655) | `milopy.__version__` is 0.0.999, distribution metadata is 0.0.99 |
| 0.1.1 | [296b5bf](https://github.com/emdann/milopy/tree/296b5bfc3b3eabe801fc2641f4575dbbe8a7a447) | Both are 0.1.1 |

Each snapshot was available by the corresponding study's publication. The papers identify package versions without Git commits. The wrapper checks both the requested module version and the complete installed `milopy/core.py` SHA-256 before running any study functions.

## Installation

Create a separate Python environment for each edition. The following example uses the open-source upstream 0.1.1 revision. For 0.0.999 substitute the full revision listed above. Both environments can use the same R installation.

```sh
python3.10 -m venv milopy-0.1.1
. milopy-0.1.1/bin/activate
python -m pip install 'pip==24.3.1' 'setuptools==70.3.0' 'wheel==0.45.1' 'cffi==1.17.1'
export R_HOME="$(R RHOME)"
export RPY2_CFFI_MODE=ABI
python -m pip install --no-build-isolation 'rpy2==3.5.17' 'numpy==1.26.4' 'pandas==1.5.3' 'scipy==1.11.4' 'anndata==0.10.9' 'scanpy==1.9.8' 'matplotlib==3.8.4' 'scikit-learn==1.3.2' 'numba==0.59.1' 'h5py==3.11.0'
python -m pip install --no-deps 'https://codeload.github.com/emdann/milopy/tar.gz/296b5bfc3b3eabe801fc2641f4575dbbe8a7a447'
```

The tested Linux environment uses Python 3.10.14, R 4.4.3, edgeR 4.4.0, limma 3.62.1 and statmod 1.5.2. To install these R packages, use Bioconductor 3.20 with R 4.4 and check the installed versions. The original Python core imports rpy2 even for graph-only runs. For an isolated R installation expose its shared library and required dependencies to the dynamic linker before launching Python. Keep `R_HOME`, the Python interpreter and the R library paths consistent. Check readiness with:

```sh
python -c 'import milopy; from rpy2.robjects.packages import importr; print(milopy.__version__, [importr(x).__rname__ for x in ("edgeR","limma","statmod")])'
```

## Example

```sh
java -jar omicsmatic.jar milopy original --edition 0.1.1 --h5ad graph.h5ad \
  --stage da --sample-col donor --design '~ condition + age' \
  --model-contrasts conditionCase-conditionControl \
  --python /path/to/milopy-0.1.1/bin/python --out new-results
```

`--stage neighborhoods` is the default. `counts` additionally runs `count_nhoods`. `da` runs these two steps followed by `DA_nhoods`. Default `--prop 0.1` and `--seed 42` reflect both upstream function signatures. Supply a one-column TSV headed `sample` to `--subset-samples` for a sample-restricted test. A formula can contain named covariates linked by `+` or `*`. A named contrast can select one coefficient or add or subtract several coefficients. Both pinned functions split the formula at `+` and `*` to look up metadata columns. Explicit intercept tokens (`~ 0 + group`, `~ group - 1`) and colon interactions (`~ a:b`) therefore fail that source lookup with ordinary metadata. Use `--add-intercept false` or `~ a * b` as appropriate. With no contrast, upstream tests the final design coefficient. A named contrast removes the intercept. For an explicit no-intercept fit without a contrast, use `--add-intercept false`.

The default graph uses `obsp['connectivities']`, `obsp['distances']` and `uns['neighbors']['params']`. A named graph such as `scvi` uses `scvi_connectivities` and `scvi_distances`. Version 0.0.999 reads the coordinate key from the **default** `neighbors` metadata even when the graph is named. Version 0.1.1 uses the named graph's metadata. A missing coordinate key triggers the original fallback to `X_pca` and a warning. The reader loads only the required metadata, graph, distances and coordinates. The original code can densify the expression matrix when version 0.1.1 explicitly uses `X`. DA densifies the neighborhood-by-sample count matrix for edgeR.

In `cells.tsv` a blank sample field records a missing sample, and a literal sample named `NA` remains `NA`. Supply the original `samples.tsv` as `--sample-levels` to native `milopy counts` when the H5AD sample categories have an explicit order or include unused levels. The rows of `membership.mtx` follow `cells.tsv`, and its columns follow `neighborhoods.tsv`. Rows of `counts.mtx` follow `neighborhoods.tsv` and columns follow `samples.tsv`. `da.tsv` retains the original neighborhood order, including untested rows, and the original fitted columns such as `logFC`, `PValue`, ordinary `FDR` and graph-weighted `SpatialFDR`. Use `runtime.json` for the selected edition, source digest, actual runtime versions and warning details. Missing runtimes or inputs produce SKIP3 with recovery instructions. Invalid graph keys, unidentified covariates, ambiguous sample assignments or failed fits produce FAIL2 and a diagnostic in `milopy.log`.

## Replaying spatial FDR on a saved result table

For the original release's ordering of equal P-values, including a zero P-value with zero weight, use the pinned interpreter above. Keep the original row order, `PValue` and `kth_distance` columns. This helper calls the same internal correction used by that release's `DA_nhoods` and writes a new table. Save it as `replay_spatial_fdr.py` and run `python replay_spatial_fdr.py da.tsv adjusted.tsv`.

```python
import sys
import anndata as ad
import pandas as pd
from milopy import core

table = pd.read_csv(sys.argv[1], sep="\t", dtype={"index_cell": str})
table.index = table.index.astype(str)
nhoods = ad.AnnData(obs=table.copy(), shape=(len(table), 0))
container = ad.AnnData(shape=(0, 0))
container.uns["nhood_adata"] = nhoods
core._graph_spatialFDR(container)
nhoods.obs.to_csv(sys.argv[2], sep="\t", index=False, na_rep="NA")
```
