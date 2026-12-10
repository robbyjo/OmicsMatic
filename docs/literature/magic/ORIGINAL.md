# Original Python MAGIC 3.0.0

`magic impute-original` runs `magic.MAGIC.fit_transform` on a cells-by-genes expression matrix. P062 named magic-impute 3.0.0 and used imputed counts for violin plots. The authors reported square-root-normalized values for several other analyses and left the detailed MAGIC options unspecified. Record the supplied assay, cell population, normalization, gene selection and diffusion settings when interpreting a plot. [P062 Methods](https://www.nature.com/articles/s41586-026-10964-z) · [Original MAGIC 3.0.0 source](https://github.com/KrishnaswamyLab/MAGIC/tree/136169cf46e862a37ed02ef45515a733dd4af56f)

## Run the original method

```sh
java -jar omicsmatic.jar magic impute-original --expression cells.tsv \
  --genes genes.txt --knn 5 --t 3 --n-pca 100 --solver exact --seed 29 \
  --export-graph true --python ./magic-runtime/env/bin/python --out magic-result
```

The TSV starts with `cell`, then one column per gene. All cell and gene names must be unique, and the input matrix must contain finite values. Use `--h5ad cells.h5ad` to operate on AnnData X. With `--layer normalized`, the original Python engine receives that layer and the recorded observation and variable names. Both dense and sparse H5AD are supported. Pass already normalized data if required by your analysis. The command performs imputation on the supplied scale.

The default settings mirror the release’s five nearest neighbours, maximum of 15 neighbours, decay of 1, diffusion time 3, up to 100 PCs and exact solver. The CLI adds a reproducible default seed of 0 and one numerical worker. Use `--n-pca none` for full-feature graph construction, `--decay none` for the unweighted neighbour kernel and `--t auto` for the package’s Procrustes-based stopping rule. Approximate diffusion can produce negative estimates. With a short named subset the upstream estimator can select exact diffusion even when approximate was requested. The package returns genes in input-column order and warns when a requested gene is absent. The CLI reports an error if the request contains no observed genes. [Original MAGIC implementation](https://github.com/KrishnaswamyLab/MAGIC/blob/136169cf46e862a37ed02ef45515a733dd4af56f/python/magic/magic.py)

`imputed.tsv` preserves cell IDs and source gene labels. `--export-graph true` writes one row per nonzero edge in the fitted affinity or transition matrix, including self-edges. The four columns are `cell`, `neighbor`, `affinity` and `transition`. `settings.tsv` records the actual library versions and options. Read `original.log`, `WARNINGS.md` and any `source-warnings.txt` for duplicate cells, unexpressed genes and numerical warnings. Exit 2 withholds the matrix for invalid data, empty requests, nonfinite output or a failed original operation. Exit 3 identifies an unavailable Python interpreter or original package. Select a working `--python` or `MAGIC_PYTHON`, then rerun with a new output directory.

## Install or restore

An existing environment must provide `magic-impute==3.0.0`; H5AD also needs anndata. For repeatable results the qualified Linux environment uses the exact P062 Python 3.10.0, NumPy 2.0.2, pandas 2.2.3, SciPy 1.15.2, scikit-learn 1.6.1, matplotlib 3.9.2 and Scanpy 1.10.4. Additional reproducibility pins include graphtools 2.1.0, scprep 1.1.0, anndata 0.11.4 and numba 0.68.1. These additional versions were selected for qualification. scprep 1.1.0 permits the paper’s pandas version through ordinary dependency resolution. MAGIC’s tag and wheel metadata identify GPL version 2. The graphtools 2.1.0 wheel metadata declares GPL version 2, while its bundled LICENSE contains the GPL version 3 text. The restore bundle preserves both records. [PyPI package](https://pypi.org/project/magic-impute/3.0.0/) · [Exact generations and wheel hashes](ORIGINAL-REFERENCES.json)

The private installer runs under system Python 3.12 or newer and verifies 50 upstream wheel digests. With the two downloaded archives, installation needs no package-index access.

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/magic/3.0.0/cpython-3.10.0-x86_64-unknown-linux-gnu-install_only-20211017T1616.tar.gz#1796934745282045' .
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/magic/3.0.0/cpython310-linux-x86_64-wheels.zip#1796934749040655' .
python3 tools/literature/magic/runtime_install.py --prefix ./magic-runtime \
  --interpreter-archive cpython-3.10.0-x86_64-unknown-linux-gnu-install_only-20211017T1616.tar.gz \
  --wheel-bundle cpython310-linux-x86_64-wheels.zip
```

Use `--download` in place of `--wheel-bundle` to retrieve and verify the exact PyPI wheels. If Linux x86-64 CPython 3.10 is already available, pass its path with `--python` instead of restoring the interpreter archive. The reference manifest also links to the public Python distribution and exact file sizes. The upstream tagged source archive includes both the 500-by-197 example and the public HMLE epithelial-cell expression file used by the independent numerical verification.

## Check numerical behavior

The original release and Scanpy wrapper both run on the same measured input in the validation. The check compares every cell and reported gene, as well as each fitted transition probability and affinity. Scanpy 1.10.4 calls the same MAGIC estimator and can store the original matrix as `.raw` when replacing expression. It also supports a PCA-only return in `.obsm`. The normal expression operation returns genes and offers its fitted graph as a separate table. [Scanpy 1.10 documentation](https://scanpy.readthedocs.io/en/1.10.x/generated/scanpy.external.pp.magic.html)
