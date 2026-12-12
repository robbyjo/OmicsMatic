# Running the original Spyrrow communication function

The optional `--python` argument runs the Python function used to score a cell neighborhood. The CLI includes `commu/basic.py` and `commu/cn.py` from the authors’ Apache-2.0 Spyrrow 0.1 repository at commit `18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77`. [Authors’ source](https://github.com/liuyunho/Spyrrow/tree/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/spyrrow/commu) · [License](https://github.com/liuyunho/Spyrrow/blob/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/LICENSE)

Use an isolated CPython 3.10.5 environment for the paper’s interpreter version. The following Linux example assumes the executable `python3.10` reports version 3.10.5. These are the dependency versions used for the adapter comparison. The PyPI distribution named `spyrrow` is a different program for polygon packing. [Paper](https://doi.org/10.1038/s41588-025-02353-5) · [CPython 3.10.5 release](https://www.python.org/downloads/release/python-3105/) · [PyPI package identity](https://pypi.org/project/spyrrow/)

```sh
python3.10 --version
python3.10 -m venv spyrrow-env
spyrrow-env/bin/python -m pip install "numpy==1.26.4" "pandas==2.2.3" "scipy==1.13.1" "opencv-python-headless==4.10.0.84" "matplotlib==3.9.4" "networkx==3.3" "shapely==2.0.6"

java -jar omicsmatic-0.4.1.jar spyrrow communication \
  --expression expression.tsv.gz --coordinates coordinates.tsv.gz \
  --interactions pairs.tsv.gz --distance 200 --python spyrrow-env/bin/python \
  --out original-scores
```

Supply one tissue coordinate system per invocation. The example's distance is in the same units as the coordinates. The upstream default is 0.04, and the original accepts pairs whose distance is strictly below the chosen threshold. The upstream function ignores its optional group and subset arguments. Select the intended cells before preparing the input tables. The expression table starts with `cell` followed by gene headers. The coordinate columns are `cell`, `x` and `y`. The interaction columns are `ligand` and `receptor`. The CLI aligns coordinate rows to expression cell IDs and preserves the order of expression rows and interaction pairs. The `scores.tsv.gz` matrix contains both communication directions and four per-cell ligand and receptor sum blocks.

**Original module import warning.** The original `cn.py` defines `call`, then executes a study-specific script at module scope. On an ordinary module import, the first statement of that script raises `NameError` for `nam`. The adapter verifies both original file digests, executes each complete source file in an isolated package namespace, checks for that exact post-definition failure, and invokes the function object that Python has already created. The `WARNINGS.md` file records the diagnostic on each original run. The adapter constructs the function’s relative database file privately from the validated ligand and receptor strings. It removes the temporary database, exchange matrix and extracted sources when execution ends. [Upstream function](https://github.com/liuyunho/Spyrrow/blob/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/spyrrow/commu/cn.py) · [Upstream scoring routines](https://github.com/liuyunho/Spyrrow/blob/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/spyrrow/commu/basic.py)

**If execution is skipped**, read `WARNINGS.md` and inspect the exit code. Exit 3 identifies a missing input, interpreter or scientific dependency. Supply the missing file or use the environment above. When installation is unavailable, omit `--python` to run the native Java operation. Exit 2 identifies an invalid input or failed calculation. For an empty neighborhood, check coordinate units and the distance cutoff. For a square-root domain error, inspect the signs of the mapped sender and receiver expression values. Each retry uses a new output directory.

The original runner sets `PYTHONHASHSEED=0` so order is reproducible. CPython 3.10.5 uses SipHash24 for strings. Other Python versions can change the order of set-derived columns and floating-point reductions. Match by full column name when comparing different releases. [Original comparison](ORIGINAL-CONTROLS.json) · [Repeat on the publication JAR](ORIGINAL-CONTROLS-P167.json)

To repeat the comparisons, run the committed control script with the distributed JAR and an empty output location. Its input archive contains the earlier independent original matrices for 21 cases. The script also checks signed and nonfinite expression, strict boundaries, missing executables and source error handling. Supply `--missing-deps-python` to exercise a Python interpreter without the scientific dependencies.

```sh
python3 tools/literature/spyrrow_original_controls.py \
  --jar omicsmatic-0.4.1.jar \
  --controls docs/literature/spyrrow-communication-development/controls.zip \
  --python spyrrow-env/bin/python --out spyrrow-controls
```
