# Direct PyWGCNA 2.2.1 module comparisons

P062 names PyWGCNA 2.2.1 for weighted gene coexpression network analysis of single-nucleus data and points to the authors’ Quick Start notebook. The paper supplies neither a fitted PyWGCNA object nor the exact input matrix and run settings. The comparisons below use unmodified original functions and identify each input independently. [P062 Methods](https://doi.org/10.1038/s41586-026-10964-z) · [Tagged Quick Start](https://github.com/mortazavilab/PyWGCNA/blob/f1d470e7c0ba33eec17afae76ab6b1e04af1a52e/tutorials/Quick_Start.ipynb)

## Original runtime

The source archive's SHA-256 is `10389093cb3248b35de3f197e615c7633c96d97a599098e092c71ea1e42aff28`. The reference run verified all five installed Python source files byte for byte against this archive. The package requires NumPy 2.1.0 or higher. The article lists Python 3.10.0 and NumPy 2.0.2. The isolated Linux qualification used CPython 3.12.3 and NumPy 2.1.3, together with the reported pandas 2.2.3, SciPy 1.15.2, scikit-learn 1.6.1, statsmodels 0.14.5 and Matplotlib 3.9.2. All 68 distributions are pinned and passed `pip check`. [PyPI source and digest](https://pypi.org/project/PyWGCNA/2.2.1/#files) · [Linux runtime lock](../../../tools/literature/pywgcna/requirements-linux.txt)

## Compared output

The independent driver constructs a new PyWGCNA object from the expression table, calls `preprocess(show=False)` and `findModules()`, and reads the direct object's gene assignments, signed eigengenes and soft-threshold table. A separate process invokes the packaged command on the same expression. The checker requires identical original sample and gene order, inclusion flags, dynamic and final colors, integer module labels, selected soft power and all eigengene column names. It compares each signed eigengene value and each of the seven power-fit statistics without permuting modules or flipping signs. [Reference driver](../../../tools/literature/pywgcna/direct_reference.py) · [Independent checker](../../../tools/literature/pywgcna/check_reference.py)

| Input | Samples | Genes retained / input | Minimum module size | Final modules | Selected power | Eigengene values |
|---|---:|---:|---:|---:|---:|---:|
| Deterministic five-block control | 64 | 142 / 143 | 12 | 6 | 17 | 384 |
| Authors’ 5xFAD tutorial, highest-variance panel | 192 | 512 / 512 | 50 | 3 | 10 | 576 |
| P062, 128 observational nuclei from each of six mice | 768 | 512 / 512 | 50 | 2 | 4 | 1,536 |

The control includes twelve independent noise features, a low-expression feature removed by the package, two case-sensitive gene names and the literal sample names `001` and `NA`. The fitted result has six modules. The source returned the same assignments and values through the packaged command. The tutorial panel uses every original sample. The tagged source CSV contains 55,448 features, of which 23,844 have an observation strictly above 1. The projection keeps the 512 eligible features with largest sample variance and restores their source column order. The original and packaged models agreed on all signed eigengenes and all 105 power-fit entries in each run, with maximum absolute difference zero. [Tagged tutorial input](https://github.com/mortazavilab/PyWGCNA/blob/f1d470e7c0ba33eec17afae76ab6b1e04af1a52e/tutorials/5xFAD_paper/expressionList.csv)

The P062 reconstruction retained all observed nuclei and features. The two original modules comprised 440 and 72 genes. The original and packaged programs returned identical assignments, signed eigengenes and all 105 power-fit entries. A fresh independent fit also recovered the prepared expression and pre-TOM adjacency. After TOM computation, that source adjacency and the resulting TOM agreed exactly with the two matrices held by the fitted model across 262,144 values apiece. This compares the reconstructed observational panel within the six-mouse study. [Public study data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292137)

All three runs used the original highest-fit fallback. The source first seeks a power for which the fitted R-squared is strictly above the cutoff and mean connectivity is at or below the cutoff. If none qualifies, it selects a power with the highest returned R-squared. The packaged command warns when this fallback supplied the result. [Original power selection](https://github.com/mortazavilab/PyWGCNA/blob/f1d470e7c0ba33eec17afae76ab6b1e04af1a52e/PyWGCNA/wgcna.py#L940-L954)

## Rerun the controls

Use a fresh working directory, the qualified Python environment and a built OmicsMatic JAR. In the following commands, `tools` is the path to `tools/literature/pywgcna` and `input.csv` is the verified original tutorial CSV.

```bash
python -m venv env
env/bin/python -m pip install -r "$tools/requirements-linux.txt"
env/bin/python -m pip check
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env/bin/python "$tools/direct_reference.py" fixture controls
env/bin/python "$tools/direct_reference.py" modules controls/coexpression.tsv direct-control --min-module-size 12
java -jar "$jar" pywgcna modules --expression controls/coexpression.tsv --min-module-size 12 --python "$PWD/env/bin/python" --out packaged-control --no-config --no-log
python "$tools/check_reference.py" controls/coexpression.tsv direct-control packaged-control control-comparison.json
env/bin/python "$tools/direct_reference.py" tutorial-panel input.csv tutorial-panel.tsv
env/bin/python "$tools/direct_reference.py" modules tutorial-panel.tsv direct-tutorial
java -jar "$jar" pywgcna modules --expression tutorial-panel.tsv --python "$PWD/env/bin/python" --out packaged-tutorial --no-config --no-log
python "$tools/check_reference.py" tutorial-panel.tsv direct-tutorial packaged-tutorial tutorial-comparison.json
```
