# scE2G enhancer–gene scoring

For a table of candidate enhancer–gene pairs with measured features, `sce2g score` calculates the scE2G v1.3 probability and quantile-normalized score for every input row. Choose `multiome` for the released Multiome power-law model or `atac` for the released scATAC power-law model. Both trained models and their calibration curves ship with the Java command. [Original application](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/scripts/model_application/run_e2g_cv.py) · [Released models](https://github.com/EngreitzLab/scE2G/tree/754ce2af985d201cf1a2e3e692aed09d233a16f1/models)

```sh
java -jar "$JAR" sce2g score --model multiome --features b_cells.tsv.gz \
  --id-columns chr,start,end,TargetGene --out b_cell_scores
```

Use a new output directory and supply ID columns present in your table. Plain TSV and gzip-compressed TSV are supported. The six required feature column names are case-sensitive. They are the names in the release’s **feature** column.

| Input | Multiome | ATAC |
| --- | --- | --- |
| Shared features | `numTSSEnhGene`, `normalizedATAC_prom`, `numNearbyEnhancers`, `ubiqExpressed`, `numCandidateEnhGene` | Same five |
| Sixth feature | `ARC.E2G.Score` | `ABC.Score` |
| Optional expression filter | `RNA_pseudobulkTPM`, default cutoff 1 | `RNA_pseudobulkTPM`, default cutoff 0 |

Use the complete set of candidate pairs used for each cell type in the source analysis. Quantile normalization ranks probabilities across the whole input table by default. Preselecting high-scoring pairs or splitting one cell type into arbitrary batches changes the ranks. For a table containing multiple cell types that the authors analyzed separately, pass the grouping field explicitly. The command then ranks each group separately and restores the original row order.

```sh
java -jar "$JAR" sce2g score --model atac --features all_cell_types.tsv.gz \
  --cell-type-column CellType --id-columns TargetGene --rank-memory-mib 128 \
  --out atac_scores
```

## Using the original Python runtime

To compare with the unmodified scE2G v1.3 scoring functions, run `sce2g score-original` with the same input, model, IDs and grouping. The adapter verifies the scoring script, fitted model and normalization reference before loading them. `--python` and `--reference` select a specific installation. If dependencies are unavailable, the run writes a warning with the installation instructions and exits with status 3. [Runtime setup and source versions](ORIGINAL.md)

## Reading the results

`results/scores.tsv.gz` preserves the 1-based `input_row`, the requested IDs and the grouping column when supplied. `E2G.Score` is the logistic model’s class-1 probability. `E2G.Score.qnorm` gives its rank-calibrated score after any expression filter. When a TPM column is present and the cutoff is nonzero, `E2G.Score.qnorm.ignoreTPM` gives the score before that filter. An expression value equal to the cutoff passes. With no TPM column or a cutoff of zero the release skips filtering and omits the extra score. The paper’s power-law operating points for calling pairs are 0.177 (Multiome) and 0.174 (ATAC), applied to the filtered normalized score. [P153 analysis and published comparisons](GWAS-BENCHMARK.md)

The input transformation uses `log(abs(x) + epsilon)` with default epsilon 0.01. If overriding epsilon, every transformed input must have a positive logarithm argument. The original application replaces missing and infinite numeric inputs with zero before scoring. Identical probabilities share their average rank. For a group containing just one nonzero probability the rank quantile is undefined. Keep that missing normalized value when comparing results.

## Warnings and recovery

- **Missing input or original runtime.** Read the run’s `WARNINGS.md`, restore the named file or install the pinned upstream environment, and retry with a new output path. Built-in Java scoring can run offline.
- **Malformed input or a failed score calculation.** Check the first reported row and column, the model’s six feature names, and the numeric format. Use the same model, epsilon and TPM cutoff as the analysis being reproduced.
- **Several cell types in one input.** Use `--cell-type-column` when those cell types were ranked separately in the original analysis. Large groups can use the disk-backed sort. Provide writable temporary space for the output and sort files.
- **A large number of zero final scores.** Inspect `RNA_pseudobulkTPM`, its units and the prefilter column before interpreting filtered scores. Set `--tpm-threshold 0` when the source workflow skips filtering.

On 270,011 constructed rows per model, ranking interleaved cell types separately reproduced the scores from separate input files. The disk-backed and in-memory sorts produced identical results. The same controls check that a nonzero singleton retains its raw probability and has a missing normalized score. [Partition comparison](PARTITION-CONTROLS.json) · [Executable checks](BUILD.json)

Scoring starts from quantified features. The study’s raw sequencing processing, model training, megamap variants and downstream GWAS interval-overlap and target-gene evaluation have separate inputs and validation requirements. [Source audit and remaining paper work](GWAS-BENCHMARK.md)
