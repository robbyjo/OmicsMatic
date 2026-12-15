# Reproducing the Harmony-PyTorch CPU comparisons

The original adapter calls `harmony.harmonize` from the verified PyPI release. R046 reports Harmony-PyTorch 0.1.7 for donor correction, and P093’s reproducibility environment also pins 0.1.7. The adapter additionally accepts 0.1.8. The 0.1.8 implementation adds an Apple Metal fallback when a GPU is requested. Both releases use float32 internally on CPU. [Release 0.1.7](https://pypi.org/project/harmony-pytorch/0.1.7/) · [Release 0.1.8](https://pypi.org/project/harmony-pytorch/0.1.8/)

## Runtime

The synthetic CPU comparisons used Python 3.8.20 with the following pins. Install each Harmony-PyTorch edition in its own environment. The PyTorch wheel command below is for Linux x86-64. Select the resulting interpreter with `--python` or `HARMONY_PYTORCH_PYTHON`.

```sh
python3.8 -m venv harmony-017
. harmony-017/bin/activate
python -m pip install 'pip==23.0.1' 'setuptools<75' 'wheel<0.46'
python -m pip install --index-url https://download.pytorch.org/whl/cpu 'torch==1.13.1+cpu'
python -m pip install 'harmony-pytorch==0.1.7' 'numpy==1.23.5' 'pandas==1.5.3' \
  'scipy==1.10.1' 'scikit-learn==1.2.2' 'psutil==5.9.8' 'threadpoolctl==3.5.0' \
  'anndata==0.8.0' 'h5py==3.8.0' 'numba==0.57.1' 'pynndescent==0.5.10'
```

Use `harmony-pytorch==0.1.8` in a separate environment to run the newer release. H5AD input uses AnnData and h5py. The P093 reference-label stage requires PyNNDescent and its Numba dependencies. The adapter fingerprints all four upstream Python source files for the selected edition. A missing or mismatched runtime produces a skip with installation guidance. Warnings and runtime versions are retained alongside the outputs.

## Correct a cell embedding

```sh
java -jar omicsmatic.jar harmony-pytorch original --edition 0.1.7 \
  --h5ad atlas.h5ad --use-rep X_pca --batch-cols donorID_unified \
  --n-jobs 1 --python /path/to/harmony-017/bin/python --out corrected
```

For TSV inputs, replace `--h5ad` and `--use-rep` with `--embedding embedding.tsv --metadata cells.tsv`. The embedding’s first column supplies unique cell IDs and the remaining columns supply finite coordinates. The metadata cell ID defaults to `cell`. A TSV matrix is read in cell-major order. PyTorch can give slightly different float32 reductions for equivalent matrices held in different memory layouts, especially with one cluster. Metadata can include extra cells and can be in any order. Cells and dimensions retain input order in `corrected.tsv`; `cells.tsv` gives the aligned batch columns. Dense H5AD arrays receive dimension labels `dim1`, `dim2`, …; stored DataFrames retain their column names.

For multiple batch columns, supply them in order, for example `--batch-cols donor,technology`. The released algorithm converts each tuple into one comma-separated category. An input with genuine commas can produce collisions. The run warns if distinct tuples share one category. Harmony’s default cluster count is the smaller of 100 and the number of cells divided by 30, rounded down. On small inputs choose `--n-clusters` explicitly and ensure `floor(cells × block-proportion)` is at least one. A zero block would prevent the original clustering loop from advancing.

The source defaults are 10 Harmony and 200 clustering iterations, `--random-state 0`, `--sigma 0.1`, `--theta 2`, `--ridge-lambda 1`, `--tau 0`, `--block-proportion 0.05`, `--correction-method fast`, `--tol-harmony 0.0001` and `--tol-clustering 0.00001`. The alternate `--correction-method original` fits the full ridge matrix. Omitting `--n-jobs` uses the original physical-core setting; supplying 1 fixes thread count for comparison. The default is CPU. When explicitly requested with `--use-gpu true`, the original checks its supported accelerators and falls back to CPU if necessary. `runtime.json` reports the actual backend. The numerical checks here used CPUs.

## P093 reference-label expert

Add `--reference labels.tsv --levels levels.tsv` to the original command to predict labels for every input cell. The first file has columns `cell` and `label` for the training subset. The second has one column, `label`, in the authors’ pandas category order, including any unused categories. The adapter selects training cells in embedding order. The published CPU pipeline uses 15 PyNNDescent candidates (`--n-neighbors 15`) and scikit-learn’s five-neighbor precomputed-distance classifier. It supports `--weights uniform` (default) or `distance`. This optional expert is one part of popV. [Original wrapper, lines 59–99](https://github.com/YosefLab/PopV/blob/47b42f52e303d97e9bf16ba19787851cf44e1dc5/popv/algorithms/_harmony.py#L59-L99) · [P093 reproducibility environment](https://github.com/YosefLab/popv-reproducibility/blob/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/reproducibility.yml#L141)

`predictions.tsv` contains the predicted category and maximum class probability. `neighbors.tsv` gives the five reference cells and distances used for each prediction. The source separately queries the approximate index for prediction and for probability. The adapter exports `probability-neighbors.tsv` if these two selected graphs differ. The historical P093 environment pinned PyTorch 2.0.1, scikit-learn 0.24.2 and PyNNDescent 0.5.10. The historical CPU comparison used Python 3.9.7, NumPy 1.24.3, pandas 2.2.1, SciPy 1.11.1, AnnData 0.8.0, h5py 3.9.0, Numba 0.58.1, llvmlite 0.41.1, psutil 5.9.5 and threadpoolctl 3.2.0. Preserve the release, row order, label levels, seed and thread settings when comparing runs. R046’s different use runs Harmony on its healthy reference PCA with a donor batch field. [R046 authors’ notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/1_QC_and_integration/2_Integration_benchmarking/02_Harmony_run.ipynb#L560-L561)

## Synthetic checks

Run the following in this directory with a fresh output directory for each command. The fixture contains 210 generated cells, seven coordinates, and known batch labels. Both input formats are checked against every output coordinate of the unmodified Python function. The expert comparison calls the original sklearn pipeline's `predict` and `predict_proba` and checks them against the packaged entry.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2
python make_fixture.py fixture
for case in default joint original-ridge one-cluster; do
  python make_fixture.py "oracle/$case" --case "$case"
done
python compare_cli.py --edition 0.1.7 --jar "$JAR" --fixture fixture --reference oracle --out compared
python compare_expert.py --edition 0.1.7 --jar "$JAR" --fixture fixture --weights uniform --out expert-uniform
python compare_expert.py --edition 0.1.7 --jar "$JAR" --fixture fixture --weights distance --out expert-distance
```
