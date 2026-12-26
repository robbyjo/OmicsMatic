# Seurat PCA in Java

Use `seurat-groups pca` to calculate one joint embedding from a scaled assay. It also works on individual samples before integration. The command accepts negative values and produces variance-weighted forward scores. It needs no R or Python installation.

[Study R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) reports Seurat 5.1.0 for 15 carotid plaque samples. Its methods describe PCA for individual samples and a second PCA after anchor integration. [Supplementary Figure S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256824.1/mmc1.pdf#page=4) shows the integrated UMAP. The paper leaves the exact reduction settings unspecified. The examples below use illustrative settings. A new fit cannot recover the published coordinates without the original inputs, feature set, implementation and settings.

## Fit after integration

For [LogNormalize integration](../seurat-multi.md), first [scale](scale.md) the corrected expression. Use `--normalize none` to avoid applying another count normalization. When working from SCT integration, use its `scale-data.tsv` directly as `--scaled` and omit the scaling command.

```sh
java -jar omicsmatic.jar seurat-groups scale --expression merged/integrated.tsv --normalize none --out scaled
java -jar omicsmatic.jar seurat-groups pca --scaled scaled/scaled.tsv --features merged/features.tsv --dims 5 --method exact --out pca
java -jar omicsmatic.jar cell-embed --method umap --engine java --matrix pca/scores.tsv --metric cosine --neighbors 30 --min-dist 0.3 --epochs 100 --init random --seed 42 --out layout
```

Inspect the [UMAP graph and coordinates](../umap-native.md) by cell ID. The example uses the native Java layout engine. Neither the UMAP backend used by the authors nor an equivalence to uwot has been established. Use paired data from the same processing stage throughout. The coordinates used to weight anchors during a merge do not represent the final joint fit.

## Choose the input and PCs

- Supply a plain or gzip-compressed tab-separated matrix with `cell` first, distinct cell IDs and unique named numeric feature columns. Use finite scaled values. Avoid control characters, padding and double quotes in identifiers. Keep raw counts separately.
- Omit `--features` to request every feature in column order. To specify a variable feature set, give one column named `gene` or `feature`, or the `feature` and `rank` columns from integration. Ranks must start at one and be consecutive in row order. Replay of supplied anchors may leave an empty feature list. Supply the original panel in that case.
- Supply exactly one of `--dims N` for PCs 1 through N or `--components 5,1,3` for an ordered subset. Every value must be positive and unique. Make the selection explicit before clustering or plotting. Selecting only part of a tied block or requesting a PC beyond numerical rank fails. Even the complete tied block can have more than one valid basis.
- `--method exact` is the Java default. It follows the [Seurat 5.1.0 non-approximate branch](https://github.com/satijalab/seurat/blob/v5.1.0/R/dimensional_reduction.R#L832-L907), which calls R's prcomp and centers the scaled features again. It does not rescale them.
- `--method uncentered` applies full SVD directly to the supplied layer. This targets the matrix in Seurat 5.1.0's default IRLBA branch. The solver is deterministic and does not emulate IRLBA iterations or its rank truncation. Centering can matter after upper clipping. Inspect `centers.tsv` and match the upstream settings before comparing outputs.

For either method, let X be the matrix entering the SVD and V the selected right singular vectors. Scores are XV. Component signs can differ across solvers. Align each loading vector and its associated scores with the same sign. The dense algorithm checks its workspace estimate. If it exceeds available Java heap, reduce the input feature panel before fitting or adjust the JVM heap with `-Xmx`. The input matrix must itself fit in memory.

## Check results before using them

| File | Interpretation |
| --- | --- |
| scores.tsv | Cells in input order with the selected PC columns in requested order. Pass this file to Java UMAP. |
| loadings.tsv | One retained feature per row. Columns correspond to scores.tsv. |
| features.tsv | Every requested feature and its disposition. Check missing names, duplicate requests and zero-variance columns before interpreting the fit. |
| centers.tsv | Observed feature means and the offsets actually subtracted. |
| variance.tsv | Selected standard deviations, total sample variance and squared deviations divided by that total. Each deviation equals `singular_value / sqrt(cells - 1)`. Total variance always uses centered features. For uncentered scores, ratios can sum to more than one. |
| manifest.yaml | Input hashes, dimensions and method settings. |

**Check stderr, analysis-status.json and WARNINGS.md.** SKIP3 means a required input was unavailable. Restore the file or omit that analysis. FAIL2 means invalid input or an unsuccessful fit. Resolve the reported cause and choose a fresh output directory. Failed and skipped fits publish no partial score tables.

## Reproduce the comparison

[Results](pca.json) cover the SeuratObject PBMC example (80 cells), generated clipped data (96 cells) and a synthetic 15-batch integration (600 cells). The [R script](../../../tools/literature/seurat_pca/reference.R) reads only `PrepDR` and `RunPCA.default` from the hash-verified Seurat 5.1.0 [source file](https://raw.githubusercontent.com/satijalab/seurat/v5.1.0/R/dimensional_reduction.R). It runs them with the installed Seurat 5.6.0 namespace, SeuratObject 5.4.0 and irlba 2.4.1, mapping the old accessor argument `slot` to `layer`. It checks the spectrum independently with R's SVD. The legacy package environment and participant data were not reconstructed.

Use R 4.6.1 with these packages, Python 3 and the saved source file. The [verifier](../../../tools/literature/seurat_pca/check.py) requires a new working directory.

```sh
python -B tools/literature/seurat_pca/check.py --jar build/cli/omicsmatic-0.4.1.jar --source dimensional_reduction.R --work check-seurat-pca
```

R and Java start from the same integrated layer for the scaling comparison. The PCA checks cover a leading block and reordered components in both modes. They compare feature identities, cell order, scores, loadings, means and variance summaries. The final test checks exact replay of the Java layout from the saved graph. Remove the generated test directory when finished.
