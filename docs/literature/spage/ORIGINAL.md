# Run the original SpaGE predictor

`spage original` imputes spatial expression from a single-cell RNA reference. Both inputs are tab-separated matrices with cells in rows, a leading cell ID and unique gene-symbol headers. The command accepts plain or gzip-compressed inputs. Supply finite normalized expression and at least 50 reference cells. Match gene symbols and species across both assays.

```sh
java -jar omicsmatic.jar spage original --spatial cortex-osmfish.tsv.gz \
  --reference cortex-reference.tsv.gz --mode predict --genes targets.txt \
  --n-pv 15 --release p009 --seed 0 --cores 1 --out novel-expression

java -jar omicsmatic.jar spage original --spatial cortex-osmfish.tsv.gz \
  --reference cortex-reference.tsv.gz --mode leave-one-out --genes measured.txt \
  --n-pv 30 --release upstream --out held-out-expression
```

| Option | Behavior |
| --- | --- |
| `--mode predict` | Fit once. Without a target list, predict all genes unique to the reference. Explicitly requesting a shared target triggers a warning because its expression contributes to alignment. |
| `--mode leave-one-out` | Remove one measured gene from the spatial alignment, refit and predict its expression. Without a target list, evaluate all common genes. |
| `--genes FILE` | One distinct reference gene per line. Leave-one-out also requires these genes in the spatial matrix. |
| `--n-pv N` | Requested principal vectors, default 15. The source retains vectors at diagonal cosine similarity greater than 0.3. |
| `--seed N`, `--rng-state FILE` | Reset NumPy before each fit, by default to seed 0. An explicit saved state reproduces a caller that advanced its generator before SpaGE. |
| `--python EXEC --source DIR` | Select an installed interpreter and the checkout containing `SpaGE/main.py`. The adapter verifies the three original source modules. |
| `--cores N --timeout-seconds N` | Set numerical library thread limits and the execution time. Defaults are one core and 86,400 seconds. |

The RNG-state JSON requires `bit_generator` equal to `MT19937`, a `keys` list of 624 unsigned 32-bit integers, integer `pos` from 0 through 624, integer `has_gauss` of 0 or 1, and finite `cached_gaussian`. Export these five tuple fields from `np.random.get_state()` in order and convert its second field with `.tolist()`. The manifest records the file’s SHA-256. Each held-out gene uses the same starting state.

## Source and environment

`upstream` selects MIT SpaGE commit `edd0fb7086eca791c6589020893eb4f034b195c7`. `p009` selects `7533cbf2275c3049561e8a17b9f7866e0e324743`. All three statistical modules at the latter commit byte-match the clock study’s vendored `SpaGE/` directory at `6fc8c3fb245d52b0c5b7abcc06e9d781d950169c`. The study's separate TISSUE copy has different source hashes. The clock used 15 principal vectors. [Original source](https://github.com/tabdelaal/SpaGE/tree/edd0fb7086eca791c6589020893eb4f034b195c7) · [Clock source](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/SpaGE) · [Verified hashes](ORIGINAL-RUNTIME.json)

This comparison ran Python 3.9.7, NumPy 1.24.3, SciPy 1.8.1, pandas 1.5.3 and scikit-learn 0.24.2. The P009 clock requirements list Python 3.10.0, NumPy 1.22.4, SciPy 1.10.1, pandas 1.5.3 and scikit-learn 1.2.2. Record source revision, numerical package versions and initial random state when comparing runs. SciPy 1.8.1 supplies the `scipy.linalg.pinv2` import required by the qualified older scikit-learn setup. [Installer](../../../tools/literature/spage/original_install.py) · [Clock requirements](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/requirements/merfish.txt)

```sh
python3 tools/literature/spage/original_install.py \
  --prefix "$HOME/.local/opt/omicsmatic/spage" --python39 /path/to/python3.9 \
  --stage /path/to/temporary/downloads
```

The installer creates an isolated environment and verifies both source imports. Exact archived source and data restore commands include GCS generations and full SHA-256 checksums. [Reference recovery](ORIGINAL-REFERENCES.json)

## Outputs and diagnostics

`predictions.tsv` contains predicted expression on the input reference scale. `metrics.tsv` reports held-out Spearman correlations and supported pairs. `run-summary.tsv` records requested and retained dimensions and supported cells by fit. `diagnostics.tsv` gives the per-cell number and sum of original cosine distances below one. `runtime.tsv` and `manifest.yaml` identify the source and run settings.

The original algorithm z-scores genes within each assay for alignment and averages the reference target expression using the selected neighbor weights. A cell with no retained neighbors can receive a literal source value of zero. One retained neighbor or zero distance sum can produce undefined weights. For mixed support, inspect `original-predictions.tsv` for literal values and `predictions.tsv` for the supported predictions, with unsupported cells marked `NA`. A wholly unsupported fit exits 2. A constant measured target yields an undefined Spearman value. A constant alignment gene makes its z-score undefined. Remove that shared feature or select a reference with variation in that feature.

SpaGE can report undefined `arccos` angles during a successful alignment. The predictor selects vectors using cosine similarities directly. Check the retained vectors and per-cell support. `WARNINGS.md` gives the relevant action. A failed worker leaves its `caller.log` alongside the warning. Missing inputs, source or Python prerequisites exit 3. Invalid matrices, incompatible targets and numerical failures exit 2. Retry in a new output directory. [Packaged controls](ORIGINAL-DIAGNOSTICS.json)

## Mouse cortex qualification

The original tutorial provided 3,405 spatial cells in seven cortical areas from osmFISH and 5,613 Allen SSp RNA cells, with all 33 spatial genes shared. Library sizes included all 30,527 RNA genes detected in at least ten cells. The spatial libraries were scaled to their median size and both assays log-transformed as in the tutorial. A separate panel uses 96 spatial and 192 reference cells. The initial evenly spaced RNA subset made Flt1 invariant. The scientific panel selects an actual Flt1-expressing cell so that each alignment gene varies. [Original mouse data](https://doi.org/10.5281/zenodo.3967291) · [Normalization and subset selection](../../../tools/literature/spage/original_inputs.py)

Eight source and packaged comparisons included both source revisions, both dataset sizes, ten reference-only genes and five independently held-out measured genes. The tutorial uses a pandas view to clip the measured gene at its 99th percentile for plotting **after each fit**. This modifies the spatial input for subsequent fits. Replaying the notebook sequence reproduces all five correlations at the printed six-decimal precision. Independent holdouts retain the original measured expression for each fit and give slightly different later correlations. [Direct comparisons](ORIGINAL-COMPARISON.json) · [Sequential notebook replay](ORIGINAL-TUTORIAL.json) · [Authors’ notebook](https://github.com/tabdelaal/SpaGE/blob/edd0fb7086eca791c6589020893eb4f034b195c7/SpaGE_Tutorial.ipynb) · [Private scientific archive](ORIGINAL-RETENTION.json)
