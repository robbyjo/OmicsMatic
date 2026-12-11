# Running the original NS-Forest analyses

`nsforest original` fits the original one-versus-all scikit-learn random forests, ranks positive-median features by binary expression, fits a decision stump for each evaluated candidate, and tests candidate combinations using the source F-beta procedure. It accepts a cell-by-gene H5AD matrix with expression in `X` and string cell-type labels in an `obs` column. Cell and feature identifiers must be unique. The code uses the supplied expression as stored. The study prepared log-normalized RNA expression separately for juvenile and adult temporal cortex nuclei. [Steyn et al.](https://doi.org/10.1038/s41588-024-01990-6) · [Author release, Scripts 14–15](https://doi.org/10.5281/zenodo.13321265)

| Engine | Code executed | Forest default |
|---|---|---:|
| `upstream` | Pinned, unmodified `nsforest/nsforest.py` distributed as NS-Forest 3.9.2.3 | 1,000 trees |
| `study` | Pinned, unmodified `Script_15.py` from the authors’ public analysis release | 30,000 trees |

The paper reports version 2.0. All five function bodies in Script 15 match the pinned v3.9-series implementation. The study changes the default target-column name to `MTG_annotation_log_normalised` and raises the forest size. Both use random state 123456 for the forest, 15 initial features, up to 10 reported binary markers, six evaluated candidates and beta 0.5. Use `--cluster-column` to select the labels in your own matrix. [Pinned upstream code](https://github.com/NLM-DIR/NSForest/blob/f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76/nsforest/nsforest.py) · [Original study script](https://zenodo.org/records/13321265/files/Script_15.py)

```sh
micromamba create --yes -p "$work/nsforest-env" --file docs/literature/ns-forest/UPSTREAM-ENVIRONMENT.lock
java -jar "$jar" nsforest original --engine study \
  --input "/analysis/juvenile cortex.h5ad" --cluster-column MTG_annotation_log_normalised \
  --clusters targets.txt --jobs 2 --python "$work/nsforest-env/bin/python" \
  --export-candidates --out forest-output
```

Give one existing target label per line in `targets.txt`. Omitting `--clusters` evaluates all observed cell types. All cells remain available for one-versus-all training and for the denominator of the binary score. The original function densifies the complete supplied `X` matrix in memory. The study’s 30,000 trees are fitted for each target cluster. `--jobs` controls scikit-learn forest parallelism and defaults to the original value of −1. `--trees` overrides the engine’s forest size. `--beta`, `--top-genes`, `--binary-genes` and `--evaluate-genes` configure the remaining source parameters.

Complete targets produce the original `NSForest_supplementary.csv` and `NSForest_markers.csv`. The adapter saves the original returned results DataFrame as `NSForest_results.csv`, including TP, TN, FP, FN, PPV and F-beta. `runtime.json` records the effective options, input shape, original engine and package versions. `manifest.yaml` identifies the underlying source and input by SHA-256. Individual-cell exchange data can remain in the user's private analysis directory.

## Native scoring from the same forest

With `--export-candidates`, the adapter observes the actual return from each original random-forest call. It records the exact binary ranking already computed by the source directly before stump evaluation, including the order of tied scores. This option fits each requested model once. `candidate-ranks.tsv` includes the forest rank, feature importance, and binary rank when the target median was positive. `candidate-expression.tsv.gz` contains the real expression values for the union of those ranked genes across all input cells and cell types. Run the native stage with the same feature counts and beta used for fitting.

```sh
java -jar "$jar" nsforest select \
  --expression forest-output/candidate-expression.tsv.gz \
  --ranks forest-output/candidate-ranks.tsv --out native-selection
```

## Verified temporal cortex results

| Input and source engine | Fit | Validation |
|---|---|---|
| 144 pediatric nuclei, three subtypes, 234 published marker genes, upstream 3.9.2.3 | 1,000 trees for each of three targets | A separate original fit matched all four marker rows, 22 supplementary rows and three result rows byte for byte. All 3,744 expression values in the handoff matched the H5AD. |
| Same 144-nucleus panel, author Script 15 | 30,000 trees for the astrocyte subtype | Independent original and packaged fits both selected ADGRV1, with F0.5 = 1. All three CSVs matched byte for byte, and all 2,160 exchanged expression values matched the H5AD. |
| 28,026 pediatric nuclei, all 32,037 genes and 75 source cell types, author Script 15 | 24 trees for the astrocyte subtype | The original program selected ADGRV1 and SLC1A3. Independent checks covered the returned confusion counts, F0.5, binary ranking, and all 420,390 exchanged expression values. |

Each panel contained eight nuclei per subtype from each of six donors. Its feature list deliberately includes published markers. The 24-tree analysis ranked all genes in the full pediatric matrix and used all available cell types for one-versus-all discrimination. Its target was `Astro L1-6 FGFR3 SLC14A1`, comprising 2,462 nuclei. The model classified 2,033 targets correctly, missed 429, and yielded 315 false positives and 25,249 true negatives. F0.5 was 0.857516 and PPV was 0.865843. This qualified full-cohort run used one original forest fit, one worker and 24 trees. It took 4 min 47 s and peaked at 20.75 GiB resident memory. The independent, separately retrained original forest comparisons used the smaller 1,000- and 30,000-tree panels. [Scientific receipt, package versions, output digests and measured runtimes](UPSTREAM-VALIDATION.json)

All nine status controls passed, including a missing matrix, missing target list or runtime, invalid labels and parameters, an occupied output, and partial or complete original target skips. The three real-study handoffs and original summary tables were retained in one restricted archive. The public receipt contains the archive digest and independently verified member hashes. [Original and packaged verification](UPSTREAM-VALIDATION.json)

## Runtime and analysis status

**Exit 3 means the analysis was skipped.** Read `WARNINGS.md` and restore the missing H5AD or cluster list, or install the supplied compatible environment and select its Python executable with `--python`. If installation is unavailable, retain the skip. The verified Linux lock includes scanpy, anndata, pandas, NumPy, SciPy and scikit-learn. [Environment lock](UPSTREAM-ENVIRONMENT.lock)

**Exit 2 means a failure.** Read `WARNINGS.md` and `original.log`. Check the target labels, matrix, numeric options and free memory. A fresh output path is required for each attempt.

**Original target skips are retained.** When none of a target’s leading forest features has a positive within-target median, the original program skips the target and returns no marker row. `cluster-status.tsv` records this per target. The command returns exit 0 and labels the run `completed-with-skips` or `completed-no-result` if every target skipped. The warning identifies these cases explicitly. The original author code suggests considering more top-ranked RF genes. [Upstream selection logic](https://github.com/NLM-DIR/NSForest/blob/f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76/nsforest/nsforest.py#L132-L157)
