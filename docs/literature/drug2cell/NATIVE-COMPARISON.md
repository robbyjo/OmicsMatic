# Native Drug2Cell scoring

The Java implementation computes per-cell scores for supplied gene sets on the supplied expression scale. A set’s mean uses every matching expression column. Duplicate target-list entries select a feature once, while repeated symbols on the expression axis select each matching column. Sets with zero matching features are omitted. The input set order and matched expression-column order are preserved. [Drug2Cell scoring documentation](https://drug2cell.readthedocs.io/en/latest/)

## Run the two scoring methods

Use a cell-by-gene expression table and a target table with `set` and `gene` columns. The second command subtracts a background estimated from expression-matched control genes.

```shell
java -jar omicsmatic.jar drug2cell score --expression cells.tsv --sets sets.tsv --method mean --out mean-scores
java -jar omicsmatic.jar drug2cell score --expression cells.tsv --sets sets.tsv --method seurat --n-bins 25 --ctrl-size 50 --seed 7 --out background-scores
```

Control pools are sampled once per expression bin and reused for all cells and sets. Genes in a target set remain eligible controls. Each occupied bin receives equal weight in that set’s background. Supply the same seed, feature order, expression values and precision to compare two seeded runs. An H5AD input can select a named layer or raw expression. [Input and output formats](../../drug2cell.md)

Sparse implicit entries contribute zero expression. For control binning, NaN entries are excluded from gene means. Dense, CSR and CSC storage can sum the same inputs in different orders. In particular, a float32 rounding difference can affect rank ties and change which control genes are selected. The Java scorer preserves sparse stored entries, including explicit zeros, and reproduces distinct CSR and CSC column reductions. NaN values and undefined control profiles can produce nonfinite output scores.

## Numerical checks

Eleven focused tests cover mean scores, duplicated feature symbols, absent targets, tied ranks, seeded sampling, eligible controls, empty bins, sparse explicit zeros, undefined values and storage-specific reductions. To repeat them from a checkout, run the following command.

```shell
./gradlew test --tests org.jlinalg.cli.Drug2CellNativeTest
```

An independent comparison used NumPy, pandas and SciPy to compute weighted matrix products on synthetic expression matrices in dense, CSR and CSC formats, in float32 and float64. Across 210 cases and 10,920 cell-by-set scores, the maximum finite absolute difference was 9.32 × 10⁻¹⁰, and all nonfinite classifications agreed. The largest absolute difference occurred in deliberately large, cancelling values. [Regression tests](../../../src/test/java/org/jlinalg/cli/Drug2CellNativeTest.java)

To repeat the independent matrix-product comparison against a packaged JAR, install NumPy, pandas, SciPy and anndata in a Python environment, then run the script below. The script uses synthetic expression values and temporary files.

```shell
python docs/literature/drug2cell/compare_native.py --jar omicsmatic.jar
```
