# GRNBoost2 expression network inference

Use `grnboost2 infer` to rank candidate transcription factor–target links from an expression matrix. The command calls the released Arboreto 0.1.6 implementation. For each target, GRNBoost2 fits a stochastic gradient-boosting model using the candidate regulators and excludes the target from its own predictors. The score measures predictive importance. Establishing regulation requires separate evidence. [Arboreto user guide](https://arboreto.readthedocs.io/en/latest/userguide.html) · [GRNBoost2 paper](https://doi.org/10.1093/bioinformatics/bty916)

## Install the runtime

These Windows PowerShell commands install the tested 64-bit Python 3.12 environment from PyPI. Run them at the repository root. The lock file specifies wheel hashes for this platform. [Windows dependency lock](literature/grnboost2/requirements-win-py312.lock)

```powershell
py -3.12 -m venv .venv-grnboost2
.\.venv-grnboost2\Scripts\python.exe -m pip install --no-deps --only-binary=:all: --require-hashes -r docs/literature/grnboost2/requirements-win-py312.lock
.\.venv-grnboost2\Scripts\python.exe -m pip check
```

The tested runtime used Python 3.12.11, Arboreto 0.1.6, Dask and distributed 2024.4.2, scikit-learn 1.4.2, NumPy 1.26.4, SciPy 1.11.4, pandas 2.1.4 and PyArrow 14.0.2. On other operating systems, install those versions into an environment with compatible platform wheels and pass its Python executable to the command. The worker selects Dask's legacy dataframe backend for Arboreto 0.1.6. [Upstream package](https://pypi.org/project/arboreto/0.1.6/) · [Upstream compatibility issue](https://github.com/aertslab/arboreto/issues/42)

## Run an analysis

Supply the expression values to analyze. For TSV input, observations are rows and genes are columns. Pass `--cell-id-column` when the first column holds observation identifiers. With `--matrix-genes`, the input is a Matrix Market matrix with genes in rows and observations in columns. The sidecar lists one gene per line in matrix order. Both formats accept gzip compression. Identifiers must be unique and expression values finite.

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar grnboost2 infer --expression cells.tsv.gz --cell-id-column cell --tf-names regulators.txt --seed 427 --workers 2 --python .\.venv-grnboost2\Scripts\python.exe --out grn-run
java -jar build/cli/omicsmatic-0.4.1.jar grnboost2 infer --expression genes-by-cells.mtx.gz --matrix-genes genes.txt --tf-names regulators.txt --seed 427 --python .\.venv-grnboost2\Scripts\python.exe --out grn-sparse
```

Choose the same assay, transformation, cell population and TF list as the study you want to compare. Without `--tf-names`, every expression gene is a candidate regulator. Without `--seed`, Arboreto uses its stochastic default. The default early-stop window is 25. Use `--early-stop-window N` to change it and `--limit N` to keep the top N links across all targets. `--workers` selects the number of local Dask workers. The default is one.

Read `adjacencies.tsv` for the transcription factor, target and positive importance in descending order. `runtime.json` records the imported versions, settings, input dimensions, matched TF count, edge count and warnings. The manifest records input hashes. Motif pruning, regulon activity scores and accessibility-region models are separate study operations.

## Warnings and required actions

| Status | What to do |
| --- | --- |
| Exit 3, analysis skipped | The Python executable or a compatible package is unavailable. Read `WARNINGS.md`, install the environment above where permitted, then pass its Python path and a new output directory. |
| Exit 2, analysis failed | Inspect the diagnostic for malformed or duplicate identifiers, a matrix/sidecar mismatch, nonfinite data, exhausted model retries or a timeout. Correct the indicated input or setting and rerun in a new directory. |
| Some TFs absent | Only exact identifiers shared by the TF list and the matrix can serve as predictors. Review case and gene nomenclature. A completely unmatched list fails. |
| Empty network or single candidate TF | Inspect expression variation and matched predictors. A constant target can yield zero positive links. When only one TF matches, Arboreto excludes its own self-link. |

From this Python environment, run the [independent numerical check](literature/grnboost2/compare_grnboost2.py) with the path to the built JAR. It compares three seeded configurations against independent scikit-learn fits.

[Catalog and study settings](literature/grnboost2/STUDIES.md)
