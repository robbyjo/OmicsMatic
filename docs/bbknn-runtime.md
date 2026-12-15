# Installing the original BBKNN runtime

The `bbknn original` command runs the BBKNN edition installed in the interpreter selected by `--python`. These Linux x86-64 commands reproduce the tested Python package set for either release. Use a Python 3.7.3 interpreter with venv support and a working C++ compiler for Annoy. Set `edition` to `1.4.1` or `1.5.1` and run the commands once for each edition you need. [BBKNN 1.4.1 on PyPI](https://pypi.org/project/bbknn/1.4.1/) · [BBKNN 1.5.1 on PyPI](https://pypi.org/project/bbknn/1.5.1/)

```sh
edition=1.4.1
python3.7 -m venv ".venv-bbknn-$edition"
runtime="$PWD/.venv-bbknn-$edition/bin/python"
"$runtime" -m pip install "pip==24.0"
"$runtime" -m pip install \
  "numpy==1.21.6" "pandas==1.3.5" "scipy==1.7.3" "scikit-learn==1.0.2" \
  "numba==0.56.4" "llvmlite==0.39.1" "umap-learn==0.5.3" \
  "annoy==1.17.3" "pynndescent==0.5.10" "anndata==0.8.0" "h5py==3.8.0" \
  "scanpy==1.9.1" "packaging==23.2" "Cython==0.29.37" \
  "importlib-metadata==6.7.0" "bbknn==$edition"
"$runtime" -c 'import bbknn, scanpy, anndata, scipy, sklearn, umap, importlib_metadata as m; print(m.version("bbknn"), scipy.__version__, sklearn.__version__)'
```

Pass the resulting absolute interpreter path to OmicsMatic.

```sh
java -jar omicsmatic.jar bbknn original --edition "$edition" --python "$runtime" \
  --h5ad atlas.h5ad --use-rep X_pca --batch-col batch --out graph
```

| Search backend | Verified releases | How to select it |
| --- | --- | --- |
| Annoy | 1.4.1 and 1.5.1 | Default approximate search. The default metric is angular in 1.4.1 and Euclidean in 1.5.1. |
| PyNNDescent | 1.5.1 | `--approx true --use-annoy false`. Each batch needs at least 11 cells. |
| SciPy cKDTree | 1.4.1 and 1.5.1 | `--approx false --metric euclidean --use-faiss false`. Use the pinned SciPy because the releases call the older `n_jobs` interface. |
| scikit-learn KDTree | 1.4.1 and 1.5.1 | `--approx false --metric l2` for Euclidean distances, or select `manhattan` or `chebyshev`. |
| FAISS CPU 1.7.4 | 1.4.1 and 1.5.1 | Install `faiss-cpu==1.7.4` in the selected environment, then use `--approx false --metric euclidean --use-faiss true`. |

FAISS is optional. Installing it changes the upstream backend choice for exact Euclidean search when FAISS use is enabled. Pin the choice explicitly when comparing runs. Both original cKDTree paths raise an index error for one neighbor per batch. For exact Euclidean geometry at one neighbor, select `--metric l2` or install the verified FAISS CPU backend. Tied neighbors can vary by backend.

The recorded `runtime.json` identifies the installed numeric dependencies, selected backend, original parameter metadata and graph dimensions. A skipped analysis has exit code 3 and an actionable message in `WARNINGS.md`. An incompatible SciPy runtime for the original cKDTree command can be resolved by choosing the pinned interpreter.
