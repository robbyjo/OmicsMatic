# ArchMap statistical transfer and uncertainty

[P083, Lotfollahi et al., Nature Genetics](https://doi.org/10.1038/s41588-026-02756-y) maps query cells into an existing atlas. These Java commands start with prepared human cell coordinates in the same fitted latent space. Supply one annotation level per run. No network, Python service, training checkpoint or upload is required for inference.

## Label transfer

```sh
java -jar omicsmatic.jar archmap transfer --reference atlas.tsv --query cells.tsv --out new-labels
```

Use UTF-8 tab-separated text with a header. Start atlas rows with `cell`, `label`, `train`, then one or more finite numeric coordinates. Set `train` to 1 on the cells that trained the KNN classifier and 0 on the remaining atlas rows. The default [released classifier training](https://github.com/theislab/archmap_data/blob/b65505f95d8dc8249b2d02483bf7c0540fd51017/mapping/classifiers/classifiers.py) removes singleton classes and uses a stratified training split. Supply actual membership from your model. This command does not recreate the split. Use at least 15 atlas rows with at least five training rows. Query rows start with `cell` and then the identical coordinate headers in order. Use distinct column names, unique IDs within each table and explicit unquoted labels.

Read `predictions.tsv` in query order. Two label columns make a distinction in the [published methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649598/) and the [released uncertainty code](https://github.com/theislab/archmap_data/blob/b65505f95d8dc8249b2d02483bf7c0540fd51017/mapping/scarches_api/uncert/uncert_metric.py) visible.

* `knn5` is the release's default sklearn classifier vote on the training rows. `knn5_votes` counts votes for the winner.
* `weighted15` is the weighted winner over the full atlas described in the paper. [scArches](https://github.com/theislab/scarches/blob/66deab332e60407ac70f84375ab849b08a5dfab9/scarches/utils/knn.py) normalizes `exp(-distance / (2 / sd)^2)` over the nearest 15 cells, using the population standard deviation of the Euclidean distances. `weighted_probability` sums the winner's weights.
* Both filtered columns use the same `uncertainty_euclidean`, the single-precision complement of the weighted probability, floored at zero. The [release mask](https://github.com/theislab/archmap_data/blob/b65505f95d8dc8249b2d02483bf7c0540fd51017/mapping/scarches_api/utils/metrics.py) assigns `Unknown` strictly above 0.5. Use `masked` to distinguish a rejection from an existing label named Unknown. The manifest reports the percentage rejected and the count of differing votes. Interpret the score as support for the weighted winner even when the five-neighbor label differs.

Label ties use Unicode code point order. A `boundary_tie` marks equal distances across either neighbor cutoff. Java uses reference order in that case, which may differ from sklearn. All equal distances yield uniform weights.

## Mahalanobis uncertainty

```sh
java -jar omicsmatic.jar archmap mahalanobis --query cells.tsv --centroids means.tsv --posterior membership.tsv --out new-scores
```

Export means and query membership probabilities from the same fitted Gaussian mixture. Means start with `component` followed by the query's coordinate headers. Use at least two components and two axes. Membership starts with `cell` followed by component IDs in mean-row order. Each query ID must occur exactly once in each table. Membership values must be in [0, 1] and sum to one within 0.000001. The command joins by ID without renormalizing.

`mahalanobis.tsv` gives the mean of the component-wise products of membership and distance, including division by component count. Distances use the sample covariance of the component means. The Java eigendecomposition drops eigenvalues at most 1e-15 times the largest and warns when rank falls. Near singularity this can differ from NumPy's direct inverse. The release scales each raw value by subtracting the query minimum and dividing by the query range plus 1e-8, then casts to float32. Keep the entire query cohort together. An isolated cell always scores zero after scaling. Neither uncertainty is a calibrated probability of a novel state.

**SKIP3** means a file is unavailable. Restore that input and retry. **FAIL2** means invalid data or execution failure. Read stderr and `WARNINGS.md` where available, check column order and numeric values, and use a fresh output directory. No predictions or scores are published for a skipped or failed analysis.

## Reproduce the comparison

The optional [verifier](archmap/verify.py) uses Python 3.14, the packages in [requirements.txt](archmap/requirements.txt), and four public source files. Download the exact raw URLs listed in `PINS` into one folder using their original basenames. The verifier checks SHA-256 before running the named functions from [ArchMap v1.0.0](https://zenodo.org/records/21908600) and scArches. It substitutes small in-memory objects for the AnnData attributes accessed by those functions.

```sh
python -m pip install -r docs/literature/archmap/requirements.txt
python docs/literature/archmap/verify.py --java java --jar omicsmatic.jar --source sources --out check.json
```

The seeded comparison uses 150 synthetic reference rows, 120 classifier training rows, 55 query rows and five fitted mixture components. Seven cells have different classifier and weighted votes. Seven cross the mask threshold. Verification requires exact labels, filtered labels and row order, absolute errors at most 1e-10 for raw means and 1e-7 for the float32 scores, plus missing-input and invalid-row exits. This checks the numerical stages only. Atlas mapping, model fitting in Java, alternative classifiers, hosted services, and the paper's biological results remain outside this comparison.
