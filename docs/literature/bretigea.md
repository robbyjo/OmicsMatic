# BRETIGEA marker scores for bulk brain expression

[Rossi et al., Nature Genetics, R015](https://doi.org/10.1038/s41588-026-02646-3)
estimated relative neuronal abundance. They **excluded the neuronal estimate from the
adjustment covariates** because it correlated strongly with expression principal
components. The authors' [preprocessing](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP1.Process_Data/1.RemoveOutliers.R)
uses gene symbols, TPM, the human marker set and 50 markers per cell type for
both centered and uncentered SVD. Their [covariate review](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP1.Process_Data/2.cleanCovs.R)
checks the centered `neu` score against expression PCs. This command estimates
the scores and optionally checks the correlations. It does no residualization,
covariate selection, TPM conversion or sample filtering.

## Run the native Java command

Supply UTF-8 tab-separated files with headers. The expression file starts with
`gene` followed by unique sample IDs. Supply finite numeric values and resolve
duplicate gene symbols upstream. The marker table has columns `markers` and `cell`.
Row order defines priority per cell type. To export the human panel once from
[BRETIGEA 1.0.3](https://github.com/cran/BRETIGEA/tree/aede355f8a792d196fec557d3eef08075274bb3a)
in R, run the following.

```r
write.table(BRETIGEA::markers_df_human_brain, "human.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
```

```text
omicsmatic bretigea score --input tpm.tsv --markers human.tsv --pcs pcs.tsv --out brain-new
```

Omit `--pcs` unless you have PC scores with a `sample` column followed by
numeric PC columns. All samples must match exactly and rows can be reordered.

* `selection.tsv` records which markers were absent, had no positive observations,
  were selected or came after the limit (`--nmarker 50` by default). Positive
  constants enter the matrix but do not orient the scores. Repeated marker rows
  retain their weight. A single cell type can be requested by subsetting the panel.
* `scores.tsv` contains relative scores per sample. **These are not percentages.**
  By default `--method SVD --scale both` reports the leading right singular vector
  after subtracting each marker's mean, followed by the raw-matrix variant
  with suffix `_unscaled`. No gene is divided by its standard deviation.
  `--scale true` or `--scale false` selects one variant with unsuffixed names.
  `--method PCA` follows R's `prcomp`, centering even with `--scale false` and
  multiplying by the leading singular value. As in [findCells](https://github.com/cran/BRETIGEA/blob/aede355f8a792d196fec557d3eef08075274bb3a/R/findCells.R),
  each score is oriented to give positive mean marker correlation.
* Optional `correlations.tsv` reports Pearson correlations by score and PC.
  The study used the first ten PCs for inspection. Correlation alone does
  not determine a covariate set for another cohort.

**Check stderr and WARNINGS.md.** A short panel with at least two usable rows
returns scores with a warning. Review symbols and the selected rows. Missing
files skip the run (exit 3). Restore the named file. Invalid input, fewer than
two usable markers, tied or zero leading components, ambiguous sign or undefined
PC correlations fail the run (exit 2). Check marker variation, sample IDs and
numeric fields. For either error use a fresh output directory after correction.
The command records input hashes and publishes no partial scores on error.

## Reproduce the comparison

```text
python docs/literature/bretigea/verify.py --java java --jar omicsmatic.jar --rscript Rscript --work fresh-dir --receipt comparison.json
```

The verifier downloads a SHA-256 pinned archive of the CRAN mirror, or accepts
the same local tarball through `--archive`. No R package installation is needed.
[reference.R](bretigea/reference.R) runs the unmodified `findCells` implementation
on the bundled Allen brain matrix (395 genes, 377 samples) with all 5,500 human
marker rows selected by [brainCells](https://github.com/cran/BRETIGEA/blob/aede355f8a792d196fec557d3eef08075274bb3a/R/brainCells.R).
It derives ten PCs for this fixture and reverses PC input row order for Java.
The comparison requires matching sample IDs, ranked marker selections, all
9,048 scores and 240 correlations within absolute error 1e-8, plus visible
short-panel warnings and atomic failure and skip behavior. This tests the
method on public data. R015 cohort estimates were not regenerated.
