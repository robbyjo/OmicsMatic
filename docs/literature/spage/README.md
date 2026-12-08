# Predict spatial gene expression with SpaGE

SpaGE estimates expression for genes missing from a spatial panel using a normalized RNA reference from the same tissue. Supply a tab-separated matrix with a unique `cell_id` first column and unique gene names in the remaining columns. Gzip files are supported. SpaGE standardizes shared features separately in each dataset and transfers target expression in the original reference units. [SpaGE method](https://doi.org/10.1093/nar/gkaa740) · [Original implementation](https://github.com/tabdelaal/SpaGE/tree/edd0fb7086eca791c6589020893eb4f034b195c7) · [Mouse brain-aging study](PAPERS.md)

## Predict or test held-out genes

```sh
omicsmatic spage predict --reference rna.tsv.gz --spatial spatial.tsv.gz \
  --genes targets.txt --n-pv 15 --out predicted

omicsmatic spage leave-one-out --reference rna.tsv.gz --spatial spatial.tsv.gz \
  --genes measured-targets.txt --n-pv 15 --out held-out

omicsmatic spage evaluate --measured spatial.tsv.gz \
  --predictions held-out/predictions.tsv --out accuracy
```

List one gene per line. Omit `--genes` to predict all reference-only genes or test every shared gene in leave-one-out mode. In `predict`, explicitly requesting a gene measured in both panels leaves it in the alignment. For a held-out accuracy estimate, use `leave-one-out`, which removes that gene from alignment and refits both PCA spaces. The evaluator matches cells by ID and reports one Spearman correlation per gene, including complete-pair counts and reasons for undefined estimates.

Each fit aligns the reference and spatial PCA loadings through a second SVD. Both datasets project onto the retained **reference** principal vectors. The cosine between paired principal vectors must exceed 0.3. For each spatial cell, SpaGE considers the 50 nearest reference cells and retains those with cosine distance below 1. With distances `d` and retained count `m`, each weight is `(1 - d / sum(d)) / (m - 1)`. Inspect `alignment.tsv` and `neighbors-summary.tsv` to see which vectors and neighbors contributed.

The default native `--pca-solver auto` follows scikit-learn 0.24 and 1.2. It switches to randomized PCA when the largest matrix dimension exceeds 500 and the requested rank is below 80% of the smaller dimension. Both fits consume the same NumPy-compatible random stream, reference first. Each held-out fit starts from the supplied initial state. Set `--seed UINT32` (default 0), or supply `--rng-state FILE.json` for studies that have already consumed random draws. Export a NumPy `get_state()` tuple as JSON with `bit_generator`, `keys` (624 unsigned integers), `pos`, `has_gauss` and `cached_gaussian`. Use `--pca-solver full` for an exact SVD sensitivity check. Java orders exact ties at the neighbor cutoff by reference row. A cutoff through equal PCA singular values can also change the selected subspace. [Numerical comparison](NATIVE-COMPARISON.json) · [Original adapter](ORIGINAL.md)

## What the mouse benchmarks reproduced

On the authors' osmFISH tutorial, the corrected default matched 105,030 individual Python predictions across eight comparisons, with maximum absolute difference 1.29e-14. The full panels contained 3,405 spatial cells and 5,613 RNA reference cells. Replacing historical randomized PCA with full SVD changed individual 15-vector predictions by up to 2.40 expression units. [Source comparisons and full-SVD sensitivity](NATIVE-COMPARISON.json)

Across two further full-size reference comparisons, all eight differences above 1e-7 among 224,730 held-out predictions occurred at flagged ties for neighbor 50. The largest difference was 0.109 expression units. Each of the three full osmFISH comparisons reproduced the published median gene-wise Spearman correlation to its reported precision. These tests measure recovery of observed genes deliberately held out. [Six benchmark designs](REVIEW.md) | [Tied-neighbor comparisons](REVIEW-FULL-PREDICTIONS.json)

## Assemble the mouse clock inputs

```sh
omicsmatic spage assemble-clock-input --measured spatial.tsv.gz \
  --predictions predicted/predictions.tsv --genes clock-feature-order.txt --out assembled
```

This command orders measured and imputed features, uses the measured value whenever a gene exists in the spatial panel, and sets negative values to zero throughout the assembled matrix. The study applied this step after cell-type-specific imputation. Its aging clock also requires the study's normalization, reference preparation, and fitted scaler and regression weights. The native `predict` result retains raw transferred values. [Study implementation and validation](PAPERS.md)

## Warnings and required action

- **Missing file or runtime (exit 3).** Read `WARNINGS.md`, restore the named prerequisite and retry in a new output directory. The native commands run with the project JAR.
- **Invalid input (exit 2).** Supply at least 50 reference cells. The positive principal-vector count must fit both cell counts and the shared training gene count in each fit. Check exact gene names, duplicate identities, and constant or nonfinite shared markers. Repair the input or explicitly revise the shared panel and document the change.
- **Unsupported neighborhood.** With zero eligible neighbors, the original empty dot product yields zero. With one eligible neighbor or a zero distance sum, weights are undefined. Inspect the cell-level diagnostic and exclude unsupported cells from biological interpretation. Missing target expression can also yield `NA`. The evaluator reports missing values and constant profiles as undefined correlations.
- **Ties.** A warning identifies cells with an exact tie at neighbor 50. Check the original runtime on the same ordered inputs when tied predictions affect the analysis.

[Build and tests](BUILD.json) · [Original source and setup](ORIGINAL.md)
