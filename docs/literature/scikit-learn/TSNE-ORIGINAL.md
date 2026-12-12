# Original scikit-learn t-SNE

Adding `--python` to `sklearn tsne` runs the two-dimensional Euclidean t-SNE estimator from the supplied scikit-learn installation. Select `1.1.3`, `1.3.2` or `1.7.1` with `--reference-version`. The adapter checks the imported release before fitting. It sets one numerical thread and records the numerical library versions.

## Input and usage

Supply a tab-separated UTF-8 matrix, optionally gzipped. The first column must be named `sample` and contain a unique identifier per observation. Remaining columns must have distinct feature names and finite numeric values. Identifiers are read literally. Output rows follow the input order.

The following command uses the six raw HFFc6 features and the paper's reported parameters.

```sh
java -jar omicsmatic.jar sklearn tsne \
  --matrix HFFc6-features-cli.tsv --reference-version 1.7.1 \
  --python /path/to/sklearn-1.7.1/bin/python \
  --standardize zscore --method barnes_hut --perplexity 80 \
  --iterations 300 --seed 123 --verbose 1 \
  --init default --learning-rate default --early-exaggeration 12 --angle 0.5 \
  --out hffc6-tsne-1.7.1
```

The study z-scored RAD, LAF, TransAB, RG, SpD and ICP, then embedded 200-kb genomic bins with perplexity 80, 300 iterations and random seed 123. It leaves the scikit-learn version, initialization and learning rate unspecified. The three reference runs measure sensitivity to those choices. [P003 Methods](https://www.nature.com/articles/s41586-025-09890-3)

| Selected release | Default initialization | Default learning rate | Iteration parameter |
| --- | --- | --- | --- |
| 1.1.3 | random | 200 | `n_iter` |
| 1.3.2 | PCA | max(samples / (4 × early exaggeration), 50) | `n_iter` |
| 1.7.1 | PCA | max(samples / (4 × early exaggeration), 50) | `max_iter` |

Choose `--init random|pca` or `--learning-rate auto` or a positive number to make these choices explicit. Use `--method exact` for upstream exact t-SNE, whose pairwise memory use grows quadratically with the number of samples. `--method barnes_hut` selects the upstream approximation. `--standardize zscore` applies scikit-learn's population-standard-deviation scaling to each input feature. For previously standardized input select `--standardize none`. [1.1 documentation](https://scikit-learn.org/1.1/modules/generated/sklearn.manifold.TSNE.html), [1.3 documentation](https://scikit-learn.org/1.3/modules/generated/sklearn.manifold.TSNE.html), [1.7 documentation](https://scikit-learn.org/1.7/modules/generated/sklearn.manifold.TSNE.html)

## Output and diagnostics

- `embedding.tsv` contains the sample identifier and coordinates `TSNE1` and `TSNE2`. The signs, orientation and scale of t-SNE axes have no biological units.
- `fit.tsv` contains sample count, feature count, Kullback–Leibler divergence, the original estimator's zero-based final iteration index, and effective learning rate.
- `runtime.json` records the selected method, initialization, learning rate and other parameters. Retain it when comparing results.
- **Skipped analysis, exit 3.** Read `WARNINGS.md`. Restore a missing matrix or supply a Python interpreter with the selected scikit-learn release. For the validated x86-64 Linux environment, install Python 3.10.17 and the wheel versions and hashes in the source receipt.
- **Invalid input or failed fit, exit 2.** Read `WARNINGS.md`. Check for nonfinite inputs, duplicate identifiers, missing variation for PCA initialization, or a perplexity greater than or equal to the sample count.
- **Early-exaggeration boundary.** A 250-iteration request can leave the original loss at the maximum finite 64-bit float. The adapter preserves this diagnostic and warns in `WARNINGS.md`. Increase the iteration budget before interpreting convergence. Version 1.1.3 can also issue warnings about upcoming changes to defaults. The effective choices appear in `runtime.json`.

For example, create a user-local reference environment for release 1.7.1 on x86-64 Linux with an available Python 3.10.17 installation. Use a separate directory and change the scikit-learn pin for either earlier release.

```sh
python3.10 -m venv sklearn-1.7.1
sklearn-1.7.1/bin/python -m pip install --only-binary=:all: \
  scikit-learn==1.7.1 numpy==1.26.4 scipy==1.13.1 joblib==1.4.2 threadpoolctl==3.5.0
```

## Reproducible comparisons

`tools/literature/scikit-learn/tsne_original_controls.py` fits a separate `sklearn.manifold.TSNE` estimator and compares every coordinate, all reported fit fields and repeatability with the worker or packaged CLI on 168 labeled observations. Controls include both methods, explicit and release-default initializations and rates, two scaling choices, angle zero and the 250-iteration boundary. Run the verifier once with each reference interpreter.

```sh
/path/to/python tools/literature/scikit-learn/tsne_original_controls.py jar /path/to/omicsmatic.jar controls.json
```

`tools/literature/scikit-learn/tsne_original_study.py` independently reconstructs a release-default fit on all 15,453 HFFc6 bins, then compares the result by genomic identifier against the packaged output. Use a new output directory for each direct fit.

```sh
/path/to/python tools/literature/scikit-learn/tsne_original_study.py direct HFFc6-features-cli.tsv direct-1.7.1 --standardize zscore
/path/to/python tools/literature/scikit-learn/tsne_original_study.py compare HFFc6-features-cli.tsv direct-1.7.1 --packaged hffc6-tsne-1.7.1 --receipt comparison.json
```

On the 168-observation controls, all 5,040 packaged coordinate values matched direct estimation across five cases and three releases. Repeated fits produced identical output bytes. All six expected failure or skip cases per release produced the recorded exit status and a warning with corrective action. [Control results](TSNE-ORIGINAL-VALIDATION.json)

On the reconstructed HFFc6 matrix, all 92,718 packaged coordinate values matched the three direct fits exactly. The terminal KL divergence was 2.6748462 for release 1.1.3, 2.4854021 for 1.3.2 and 2.4853964 for 1.7.1. Each fit stopped at index 299. Passing the independently standardized input reproduced the raw-plus-scaling result byte for byte within each release. The archive receipt identifies each fitted coordinate matrix by hash. [Study comparison and archive receipt](TSNE-ORIGINAL-P003.json)

The release source receipt includes exact distributions, hashes, and installed-source and compiled-library checks. [Source receipt](TSNE-ORIGINAL-SOURCES.json)
