# Original TISSUE uncertainty calibration

`tissue original` computes spatial variability, calibration scores and conformal prediction intervals for a cell-by-gene prediction matrix. Supply **held-out predictions for the measured calibration genes**. Reusing expression used to train its own prediction can underestimate uncertainty.

```sh
java -jar omicsmatic.jar tissue original --release p009 \
  --observed measured.tsv --predicted predicted.tsv --calibration-genes calibration.txt \
  --coordinates xy.tsv --graph-method fixed_radius --neighbors 15 --weight exp_cos \
  --k 4 --k2 1 --n-pc 15 --alpha .33 --symmetric false --out calibrated
```

| Input or option | Format and behavior |
| --- | --- |
| `--observed`, `--predicted` | Cells in rows, first header `cell_id`, then unique gene headers. Plain or gzip-compressed TSV. Exact cell keys match across inputs and are reordered to the observed axis. |
| `--calibration-genes` | One distinct measured gene per line. Each must occur in both matrices with matching case. The prediction matrix can also include targets absent from the spatial assay. |
| `--coordinates` | Columns `cell_id,x,y`. Original Squidpy constructs the graph. `--graph-method` supports `fixed_radius`, `fixed`, `radius`, `delaunay` and `delaunay_radius`. The neighbor count defaults to 15. |
| `--graph` | Alternative to coordinates, with columns `cell_id,neighbor,weight`. Supply one row per positive directed edge and a positive self-edge for every cell. |
| `--weight` | `uniform`, `exp_cos` or `spatial_connectivities`. P009 defaults to `uniform`. Release 1.0.1 defaults to `exp_cos` with `--weight-n-pc 10`. Set that option to 0 for full-expression cosine weights. P009 uses full-expression cosine weights. |
| `--k`, `--k2` | Four gene groups and two cell groups by default. Both accept `auto`. Optional PCA dimensions `--n-pc` and `--n-pc2` affect clustering. Zero disables that projection. |
| `--grouping none` | Uses the original one-group path, `k=1,k2=1`. Both source revisions reference uninitialized group-count variables in their bare Python `grouping_method=None` path. |
| `--groups` | Optional externally defined cell-by-predicted-gene group matrix. Use nonnegative integer labels. The worker applies these labels to the original interval calibration. |
| `--alpha`, `--symmetric` | Default miscoverage .33 and symmetric calibration. Asymmetric calibration uses separate negative and positive residual score distributions. |
| `--add-one`, `--mean-normalized` | The default adds one to variability. Mean normalization is available in P009 only. |
| `--conditions`, `--group1`, `--group2` | To run the original multiple-imputation t-test, supply `cell_id,condition` and two group names. `--n-imputations` defaults to 100. `--mi-symmetric` defaults to false independently of interval symmetry. |

`--seed` defaults to 0. `--cores` controls numerical libraries and defaults to one. `--timeout-seconds` sets the wall time. `--python` and `--source` select the interpreter and directory containing the original `tissue/main.py` and `tissue/downstream.py`.

## Outputs and warnings

`variability.tsv`, `groups.tsv`, `lower.tsv` and `upper.tsv` cover all predicted genes. `residuals.tsv` gives measured minus predicted expression. `scores.tsv` gives the absolute residual divided by variability for each calibration gene. `graph.tsv` contains the actual directed graph. `mi.tsv`, when requested, includes the original t statistic, pooled mean difference, P value and within- and between-imputation variances.

**Read `WARNINGS.md` before interpreting intervals.** Original TISSUE uses the pooled calibration distribution when a stratum has fewer than 100 eligible scores, or fewer than 100 on either side for asymmetric intervals. Empty tails can persist. The adapter preserves undefined bounds as `NA`, reports their number and writes valid companion tables. It also reports numerical warnings and cells with only a self-edge.

Exit 3 gives restoration instructions for missing inputs, dependencies or exact source. Exit 2 indicates invalid input or computation failure. A failed worker preserves its traceback in `caller.log`. Retry in a new output directory. For P009, `--n-pc2` must fit the number of genes within each stratum even when `--k2 1`. With 32 tutorial genes split into four groups, 15 within-group components exceeded one group’s size. One component gave the empirical single-cell-group comparison. [Packaged diagnostic checks](ORIGINAL-DIAGNOSTICS.json)

## Software and data

The P009 study’s vendored source identifies itself as 0.0.1. Its package-wide behavior is identified by source hashes and the study commit. Comparing Python function syntax trees found 17 matching core functions and 14 matching downstream functions in the earlier MIT source history. The study changed its spatial and RNA loaders to exclude genes containing missing measurements. The 1.0.1 profile selects the PyPI wheel. Both its statistical modules match the March 2024 method repository at `ffc35998004ecf44eaf2aedf774c2f6a2292e7b9`. The aging-study repository has no repository-wide software-license declaration. Its modified files are restored directly from the authors. [Runtime and source audit](ORIGINAL-RUNTIME.json) · [P009 source](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/imputation/TISSUE/tissue) · [Released package](https://pypi.org/project/tissue-sc/1.0.1/) · [Method paper](https://doi.org/10.1038/s41592-024-02184-y)

The numerical environment uses the study’s Squidpy 1.2.3, Scanpy 1.9.1, NumPy 1.22.4, SciPy 1.9.3, scikit-learn 1.1.3 and pandas 1.5.1. Python 3.8.20 was qualified. The study lists Python 3.8.13. Restore the source checkout into `source/`, the study modules into `paper/tissue/` and the wheel into `wheel/` using the recorded URLs, versions and checksums. [Source restoration record](ORIGINAL-REFERENCES.json) · [Environment installer](../../../tools/literature/tissue/original_install.py) · [Study dependency list](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/requirements/geneimputation.txt)

```sh
python3 tools/literature/tissue/original_install.py --stage /path/to/source-staging \
  --python38 /path/to/python3.8 --prefix "$HOME/.local/opt/omicsmatic/tissue"
```

## Qualification on mouse cortex

The authors’ tutorial supplies 3,405 osmFISH spatial cells and 1,000 single-cell RNA reference cells. We ran the original loading, normalization and SpaGE prediction with 10 folds and 10 principal vectors. We held Plp1 out of the spatial inputs and preserved its measured expression for coverage assessment. The other 31 genes provided out-of-fold calibration scores. Seeded comparisons used a global NumPy seed of 0 before fitting the target and the source’s fold-shuffle seed of 444.

Six comparisons exercise both releases, the full tutorial and a 320-cell subset, direct graph construction, positive distance-based edge weights, external groups, pooled scores and multiple-imputation testing. The tutorial’s interval comment says 67% coverage, but its executable example sets `alpha_level=0.23`, which requests 77% nominal coverage. The published-code comparison uses .23. The tutorial’s downstream A/B condition divides the ordered cells into halves and is a technical within-section comparison. [Original tutorial](https://github.com/sunericd/TISSUE/blob/ffc35998004ecf44eaf2aedf774c2f6a2292e7b9/README.md) · [Original numerical comparisons](ORIGINAL-COMPARISON.json) · [Scientific archive](ORIGINAL-RETENTION.json)

The released tutorial printed a Plp1 t statistic of −2.38565 and P = 0.02371. With the recorded starting state and ten imputations, both the direct and packaged 1.0.1 runs produced −1.95990 and P = 0.06023. The notebook does not supply the full random state of its published result. Its nominal 77% intervals covered the measured Plp1 level in 2,930 of 3,405 cells in the seeded run. Coverage here describes this one held-out gene and section. [Original results](ORIGINAL-COMPARISON.json)

The verified private mouse archive contains the exact NumPy MT19937 states captured immediately before the original multiple-imputation calls. The P009 whole-section fit had already advanced the generator through clustering. Both independent state-capture runs reproduced every original graph, statistic and interval table byte for byte. Retrieve the state for the corresponding release with either command. [Archive path, size and checksum](ORIGINAL-RETENTION.json)

```sh
archive="$HOME/.local/share/omicsmatic/tissue/original/cortex-32218e126ca2.tar.gz"
tar -xOf "$archive" rng-replay/p009-full/pre-mi.json > p009-pre-mi.json
tar -xOf "$archive" rng-replay/release-full/pre-mi.json > release-pre-mi.json
```
