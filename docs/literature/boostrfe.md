# BoostRFE for signed effects and magnitudes in P023

[Ota et al., Nature](https://doi.org/10.1038/s41586-025-09866-3) used boosted
regression to predict the direction and magnitude of human gene effects for
GeneBayes. The Java command prepares both statistical targets, then optionally
runs [shap-hypetune 0.2.7](https://pypi.org/project/shap-hypetune/0.2.7/)
BoostRFE with XGBoost 1.7.6. It starts from a joined gene table. Raw data
processing, generating embeddings and fitting GeneBayes are outside this command.

> **Check these results before reuse.** Both [P023 v3 scripts](https://doi.org/10.5281/zenodo.17174974)
> set `min_features_to_select=X.shape[1]`. At that floor the selector keeps
> every column. The scalar grid also yields one candidate despite `n_iter=150`.
> The scripts **sum predictions from every chromosome model**, including models
> trained on the gene. Even the separate held-out prediction uses that fold
> for early stopping. Neither output gives an independent accuracy estimate.

## Input and use

Supply one tab-separated row per gene in the order to use for training.
Resolve duplicate genes before running the command. Include these columns.

| Field | Meaning |
| --- | --- |
| `ensg` | Unique gene identifier |
| `chrom` | `chr1` through `chr22` or `chrX` |
| `beta`, `standard_error` | Finite estimated effect and strictly positive standard error |
| `post_mean` | Numeric baseline predictor from the study's s_het table, required for fitting |
| Other numeric columns | Predictors in header order, for example cell-type measurements or precomputed embedding components |

The response columns, `ensg`, `chrom`, `hgnc`, `gene`, `gene_x`, `gene_y` and `z`
are excluded from prediction. Every remaining column is used. Remove unintended
predictors and variables derived from the outcome. Use literal `NA` for missing
predictors. Each validation chromosome needs variation in both targets.

Run the native Java step alone with a fresh output directory.

```sh
java -jar omicsmatic.jar boostrfe targets --input joined.tsv --out responses
```

`targets.tsv` contains signed response `1000 * beta` and weight
`1 / standard_error²`. The magnitude response is the ascending dense rank of
`1000 * beta² - 1000 * standard_error²` over the whole table, starting at one
with ties sharing a rank and all weights set to one.

For fitting, install the [tested requirements](boostrfe/requirements.txt) in
a private Python 3.11 environment. On Windows use the environment's
`Scripts\python.exe` in place of `.boost/bin/python`.

```sh
python3.11 -m venv .boost
.boost/bin/python -m pip install -r docs/literature/boostrfe/requirements.txt
java -jar omicsmatic.jar boostrfe fit --input joined.tsv --python .boost/bin/python --out study
java -jar omicsmatic.jar boostrfe fit --input joined.tsv --python .boost/bin/python --minimum 2 --out selection
```

The first fit keeps the P023 floor. To exercise recursive SHAP elimination,
choose a smaller positive `--minimum` than the predictor count. BoostRFE
evaluates subsets in steps of one down to that floor and chooses by validation
loss. This changes the published procedure. Inspect the retained features in
each model separately.

* Default `--chromosomes study` requires all 23 folds. For an explicit subset use
  `--chromosomes present` with at least two chromosomes. Fewer folds change the
  scale of the sums.
* CPU `--tree-method hist` uses one thread. The authors requested GPU 0.
  `--tree-method gpu_hist` first probes CUDA. Only CPU was validated here.
  The tree methods may produce different predictions.
* Each fit uses 1,000 trees at most, depth 4, learning rate 0.1, child weight 3,
  L1 penalty 64, L2 penalty 0 and row subsampling 0.5. Early stopping uses
  20 rounds and negative Spearman correlation. The provider time limit is
  86,400 seconds by default, adjustable via `--timeout` up to 604,800.

## Read the output

* `features.tsv` combines the signed and magnitude prediction sums under
  `pred_beta` and `pred_magnitude`. The units are those of the transformed targets.
  `heldout.tsv` reports each gene's single validation prediction per target.
* `selection.tsv` records rankings and selected flags. `history.tsv` records
  the negative Spearman loss at each predictor count. `folds.tsv` reports
  counts, zero-based best iteration, baseline, validation and training
  Spearman correlations. Undefined baseline or training correlations are `NA`.
* Check `analysis-status.json`, `WARNINGS.md`, `manifest.yaml`, `versions.tsv`
  and `engine.log` before using a fit. The legacy XGBoost fit API can emit
  deprecation notices.

**SKIP3** means an input or interpreter is unavailable, the pinned runtime is
missing or changed, or the GPU probe failed. Restore inputs and install the
specified wheel versions in a private environment. If installation is
prohibited, skip the fit. The native targets remain available. For CUDA
failure explicitly request CPU if appropriate.

**FAIL2** means invalid settings, malformed data or failed execution.
Check headers, gene IDs, predictor variation, finite values and chromosome
coverage. Inspect the engine diagnostic for invalid validation scores.
Use a new output directory on retry. Only consume successful results.

## Reproduce the CPU checks

[Zenodo release 17174974](https://doi.org/10.5281/zenodo.17174974) contains
`m_ota_causal_geneRegulation_paper_v3.zip`. The optional [fetch script](boostrfe/fetch.py)
retrieves five ZIP members by byte range and checks the member names,
lengths and CRCs. It does not download or verify the complete archive. If
range requests fail, extract the following members manually into one
directory with their original basenames.

* `code/data_preparation/GeneBayes/prepare_features.py`
* `code/data_preparation/GeneBayes/prepare_features_signed.py`
* `data/LoF/raw_burden/Backman_2021_86_M1_001.summary_statistics.csv`
* `data/LoF/GeneBayes_geneFeatures/s_het.tsv`
* `data/LoF/GeneBayes_geneFeatures/celltype_nTPM.tsv`

Use new directories and receipt filenames. Pass the path of the actual
Java executable.

```sh
.boost/bin/python -I -B docs/literature/boostrfe/fetch.py --source p023-source
.boost/bin/python -I -B docs/literature/boostrfe/verify.py --source p023-source --java /path/to/bin/java --jar omicsmatic.jar --work p023-check --receipt p023.json
```

[The verifier](boostrfe/verify.py) checks five SHA-256 pins before executing
the original numerical blocks, adapting them to single-thread CPU hist and
recording audit values. It joins public trait 86 statistics to a reduced
panel of `post_mean`, `Adipocytes`, `Alveolar_cells_type_1` and
`effect_allele_frequency`. It retains the first row per gene and excludes
743 rows without a study chromosome. This gives 17,794 genes and 46 models.
The check compares both targets and weights, predictions, ranks, loss
histories, best iterations and correlations. A second case covers 512
synthetic genes, two chromosomes and four predictors. It lowers the floor
to two, uses the fitted selector for prediction and checks all 12 candidate
scores plus actual elimination. Missing Python and invalid settings exercise
exit codes 3 and 2. The receipt records the tested JAR and result hashes.
The reduced public comparison does not establish agreement with the full
study predictor matrix, historical GPU environment or clinical results.
