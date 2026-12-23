# DESeq2 regularized log for exploratory expression analysis

Pass `rlog.tsv` to [sample PCA](deseq2-pca.md) to inspect variation across samples.

Use `deseq2-normalize rlog` for a sample correlation matrix, PCA or heatmap. It takes nonnegative integer counts and returns log₂ expression, shrinking noisy differences across samples. The [DESeq2 rlog documentation](https://rdrr.io/bioc/DESeq2/man/rlog.html) describes the transformation. Keep the original counts and design for [differential testing](DESEQ2_TOOLS.md).

**Check the fit status before interpreting a gene.** An `iteration_limit` row contains the last estimate. It can change substantially with small differences in input precision. The Java and original-package estimates are reported separately when a replay is available.

## Run the example

Use the [240-gene count table](../../examples/deseq2-inference/counts.tsv) from the repository root. Replace `omicsmatic.jar` with your executable JAR and `R_PATH` with the full path to Rscript. Quote paths containing spaces. The fixed variance 0.25 is an example for these synthetic counts. Omit it to estimate the variance on your own training data.

```sh
java -jar omicsmatic.jar deseq2-normalize rlog --counts examples/deseq2-inference/counts.tsv --fit mean --rscript R_PATH --beta-prior-var 0.25 --out demo-fit --no-config --no-log
java -jar omicsmatic.jar deseq2-normalize rlog --counts examples/deseq2-inference/counts.tsv --dispersions demo-fit/dispersions.tsv --factors demo-fit/size-factors.tsv --beta-prior-var 0.25 --out demo-native --no-config --no-log
java -jar omicsmatic.jar deseq2-normalize rlog --counts examples/deseq2-inference/counts.tsv --dispersions demo-fit/dispersions.tsv --factors demo-fit/size-factors.tsv --intercepts demo-fit/intercepts.tsv --beta-prior-var 0.25 --out demo-frozen --no-config --no-log
```

1. The first command fits a mean dispersion trend with R 4.6.1 and DESeq2 1.52.0. Java computes the transformation. If any fits reach the limit, the bridge reruns those rows using DESeq2's QR solver. Optionally provide `--libraries` with a platform-separated list of R library directories. Each R process has a default timeout of 3,600 seconds, adjustable via `--timeout`.
2. The second command uses only Java. Supply the fitted dispersion at each gene's mean. The table must match the input genes exactly. For a saved analysis, also reuse the matching size factors.
3. The third command fixes the intercepts and variance. This is a different fit from estimating the intercepts again. A training intercept of `-Inf` masks the gene and returns zeros, even if a later count is positive. Inspect these rows when projecting new samples.

## Choose inputs

Use unquoted UTF-8 tab-separated files. Row and column names must match in order. The count reader supports up to 20 million entries and 2 million rows.

| Input | Contents and behavior |
| --- | --- |
| `--counts` | Header `gene` followed by unique sample IDs. Provide integers. The command never rounds quantifier estimates. |
| `--dispersions` | Columns `gene` and `dispersion`. Use positive fitted `dispFit` values. `NA` is allowed only for omitted rows. A VST grid or a list of final gene-wise MAP dispersions cannot substitute for this table. |
| `--fit` | Alternative to supplied dispersions. Choose `parametric`, `mean` or `local`. All genes enter the fit. Check the actual trend and any fallback in the manifest and `fit-messages.txt`. |
| `--groups` | Optional `sample` and `group` columns for a replicated single-factor dispersion fit. Without this input the design is intercept-only. Group labels influence the dispersion estimate. They are never subtracted from the matrix. |
| `--type` | Size factor estimation with `ratio` (default) or `poscounts`. With `--fit` use original DESeq2 estimation. With `--dispersions` use the native estimator. |
| `--factors` | Supply a `sample`, `size_factor` table instead of estimating size factors. The normalization export with an additional `selected_gene_entries` column is also accepted. |
| `--normalization-factors` | Positive gene-by-sample factors with the same header and genes as the counts. Choose only one of these factors, sample factors and `--type`. |
| `--beta-prior-var` | Optional positive variance on the log₂ scale. Without it the code matches the weighted 95th percentile of absolute log changes to a normal distribution. |
| `--intercepts` | Optional `gene`, `intercept` table with fixed log₂ values or `-Inf`. For a frozen prior supply the training `--beta-prior-var` as well. |

Java fits the penalized negative-binomial model for each retained gene. It eliminates the sample terms algebraically, using a linear number of operations per iteration. The mean floor is 0.5 and the relative deviance tolerance is 10⁻⁴. With no supplied intercept the code applies a weak intercept penalty and returns zero for all-zero genes. For the original inference workflow and more complex designs, see [DESeq2 tools](DESEQ2_TOOLS.md). For a different transformation, see [variance stabilization](deseq2-vst.md).

## Read the output and act on warnings

- `rlog.tsv` begins with `feature_id` and preserves every sample and gene in order. You can pass it directly to [limma batch adjustment](limma-batch.md). Inspect your donor and cell-type design first.
- `prior.tsv`, `intercepts.tsv`, `dispersions.tsv` and, when applicable, `size-factors.tsv` record model inputs for reuse. Keep the original normalization-factor matrix if supplied.
- `fit.tsv` gives each gene's iteration count, status, result source and maximum absolute expression change on replay. Inspect `all_zero`, `masked` and `iteration_limit` rows. The original solver also stops at 100 iterations. A replay does not establish convergence. In the fitted route, `last-iterate.tsv` retains the Java intercept and expression for each replayed row. The manifest records the replay prior. In the standalone route the Java last estimates remain in the main output.
- A sparsity warning flags datasets where one sample supplies over 90% of normalized counts for more than 10% of genes with normalized totals above 100. Inspect those genes before choosing a transformation.
- Read the console, `WARNINGS.md` and `analysis-status.json`. **SKIP3** means a required file, runtime or library is unavailable. Restore it where permitted, or run the Java route with an appropriate fitted table. **FAIL2** means the input, settings, fit or output path needs correction. Retry in a fresh directory. Neither exit code publishes partial numerical tables.

## What the papers used

| Paper | Reported use |
| --- | --- |
| [P013](https://doi.org/10.1038/s41586-024-08333-9) | DESeq2 1.22.2, exclusion of all-zero rows, regularized log, then top-500 variable-gene correlations and PCA. |
| [P046](https://doi.org/10.1038/s41586-026-10987-6) | Regularized-log expression and adjustment for individual differences before clustering. The DESeq2 version and exact transformation settings are unspecified. |
| [P049](https://doi.org/10.1038/s41586-026-10981-y) | DESeq2 1.44 on retinal pseudobulks before resilience regression. |
| [P220](https://doi.org/10.1016/j.ajhg.2025.08.013) | DESeq2 1.42.0 and a regularized-log mRNA matrix for GSEA. The separate differential expression filter is not automatically applied here. |

The [source record](deseq2-rlog/REFERENCES.json) identifies the relevant article paragraphs and implementation files. The tests target DESeq2 1.52.0. None of the four papers specifies every rlog option. Only P046 has a study-specific input comparison here.

## Reproduce the comparison

Python 3.11 or newer, R 4.6.1, tximport 1.40.0 and DESeq2 1.52.0 are needed for the original reference check. Where installation is unavailable, skip this check and retain the warning. Restore the [14 original 4DN files](limma-batch/REFERENCES.json) in `inputs/rna/` and the pinned `airway_1.32.0.tar.gz` in `inputs/`. Use fresh output directories.

```sh
python tools/literature/deseq2_rlog/check.py --dataset inputs --reference original
python tools/literature/deseq2_rlog/check.py --reference original --jar omicsmatic.jar --out comparison
```

[Comparison results](deseq2-rlog/RESULTS.json) include all rows, including missing dispersions on all-zero genes, fitted intercepts, expression and iteration counts. The P046 reference retains 59,526 genes and 14 samples. The [count import](limma-batch.md) matches all 833,364 expected counts, rounds fractional counts and uses blind rlog without transcript-length offsets because 595 positive counts have zero effective length. The separate human airway comparison retains all 63,677 genes and uses treatment groups when fitting dispersion. Smaller controls cover a local trend, positive-count factors, supplied sample factors, a normalization matrix and a frozen mask.

**Known numerical sensitivity.** In P046, 1,922 genes reached the iteration limit. With the original factors and dispersions supplied, two of those genes (`ENSG00000105509.10` and `ENSG00000163687.13`) differed from DESeq2 above 10⁻⁸ in standalone mode. The maximum difference was 0.000650 rounded up. During development, re-estimating size factors separately before fitting dispersion increased the maximum difference to 0.3781. The fitted route therefore keeps normalization and dispersion fitting together in the original package and replays limit rows. Review the flags in either route.
