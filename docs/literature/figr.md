# FigR scoring for P153

Use `figr score` to compare prepared human expression and accessibility measurements over the same ordered cells. The Java command takes a user-defined pair table and precomputed background matches. It has no R, Python, network or installation requirements.

```sh
java -jar omicsmatic.jar figr score --rna rna.tsv --atac atac.tsv --pairs pairs.tsv --background background.tsv --out new-result
```

## What to supply

Use tab-separated tables with headers. Matrix rows and cell columns must have unique, nonblank IDs. Preserve spelling and omit surrounding whitespace. Use finite numeric values and at least two cells. Signed, normalized measurements are accepted. Keep the matrices small enough for dense rank arrays in memory.

| Option | Required columns and interpretation |
| --- | --- |
| `--rna` | `gene_id` and then one column per cell. Each row is a prepared expression profile. |
| `--atac` | `peak_id` and then the same cell columns in the same order. Include all target and background rows. |
| `--pairs` | `gene_id` and `peak_id`. Each row selects a pair of matrix rows. Repeated pairs retain their positions. |
| `--background` | One row per target peak with `peak_id` and exactly `bg1` through `bg100` in order. Each draw is an ATAC row **ID**. Preserve repeated draws, including self matches. |

The [P153 article](https://doi.org/10.1038/s41588-026-02695-8) describes the comparison across cell types. Its [PBMC notebook](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/PBMC/FigR/PBMC.FigR.250211.ipynb) supplies prepared matrices and uses 100 chromVAR draws matched for accessibility and GC content. When importing those draws, translate indices to unique peak IDs using the original row order. Verify matching quality independently. The command cannot establish it from identifiers.

## Interpreting the files

`scores.tsv` follows pair order. The [FigR 0.1.0 correlation function](https://github.com/buenrostrolab/FigR/blob/094f5aa036aa9dc09b85d60c13dd9ead7da416fd/R/DORCs.R#L7-L32) uses Spearman correlation with average ranks for ties. The P153 notebook retains both signs and multiple pairs per peak. For each pair the expression row stays fixed while each draw replaces the accessibility row.

- `rObs` is the observed rank correlation. `rBgMean` and `rBgSD` summarize the 100 background correlations using the sample standard deviation with denominator 99.
- `pvalZ` is one minus the lower normal CDF at `rObs`, using that mean and SD. It can round to zero. It has no multiple-testing adjustment.
- **Check WARNINGS.md before interpretation.** Constant target accessibility produces `NA` for the observed correlation and tail. Zero background SD gives the R step function, one below the mean and zero at or above it. Review these rows separately.

**SKIP3** means a required file is unavailable. Restore the indicated file. **FAIL2** means a malformed option, invalid matrix or match, undefined background correlation, or another processing error. Check IDs, cell order, row widths and constant rows. The notebook stops on undefined background correlations. Neither failure publishes scores. Check stderr and, when created, `analysis-status.json` and `WARNINGS.md`. Retry with a new output directory.

This implementation covers statistical scoring on supplied data only. Normalization, candidate selection, background generation, downstream interpretation and the paper's biological benchmark remain outside the scope.

## Recheck the packaged command

The [verifier](figr/verify.py) uses Python 3 with the standard library. It checks three source hashes before executing the original FigR `chunkCore`, the notebook's background substitution statements and its final statistical expressions. A sequential harness replaces the notebook's parallel scheduling. It checks pair identity, order, four score fields to absolute tolerance `1e-12`, missing values, degenerate backgrounds, and two error paths. The fixture is synthetic and contains 31 cells and 100 pair rows.

Download these pinned files into a local source folder using the specified filenames. Preserve the original bytes.

| Local name | Source |
| --- | --- |
| `DESCRIPTION` | [FigR package metadata](https://raw.githubusercontent.com/buenrostrolab/FigR/094f5aa036aa9dc09b85d60c13dd9ead7da416fd/DESCRIPTION) |
| `DORCs.R` | [FigR source](https://raw.githubusercontent.com/buenrostrolab/FigR/094f5aa036aa9dc09b85d60c13dd9ead7da416fd/R/DORCs.R) |
| `PBMC.ipynb` | [P153 analysis notebook](https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/PBMC/FigR/PBMC.FigR.250211.ipynb) |

Use R with Matrix and matrixStats available. The verifier recognizes an optional private `Rlib` directory under `--source`. Validation used R 4.6.1, Matrix 1.7.5 and matrixStats 1.6.0. The notebook reports Matrix 1.6-5 and matrixStats 1.3.0. Expect an R zero-standard-deviation warning from the intentionally constant target. No study measurements are needed.

```sh
python docs/literature/figr/verify.py --java java --jar omicsmatic.jar --rscript Rscript --source source-folder --out report.json
```
