# Repeated measurements with limma in Java

Use `limma-tools fit --block subjects.tsv` for a single grouping variable such as a donor measured at several visits. All pairs of observations in one block share a common correlation. Different blocks are independent. R is only needed to rerun the reference comparisons.

## A paired contrast

[The cartilage analysis, P182](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/) describes filtered counts, voom precision weights, individual blocking and TREAT with a 1.2-fold threshold. For log2 expression the corresponding absolute threshold is log2(1.2) ≈ 0.2630344. The following example illustrates the model choices. The study's feature filtering, normalization, donor assignments and original inputs must be determined separately.

Use a complete filtered count matrix with a `feature` column and one column per sample. Provide a full-rank `design.tsv` with columns `sample`, `intercept` and `high` in this example. Code the intercept as 1 and high grade as 1 versus 0 for low grade. Give `contrasts.tsv` the columns `term` and `high_minus_low`, with values 0 and 1 for the intercept and grade rows respectively.

Use two tab-separated columns in `subjects.tsv` in exact expression column order. Include every sample once. The same subject may occur on nonadjacent rows. For example, the first four rows could be

```tsv
sample	block
A_low	A
B_low	B
A_high	A
B_high	B
```

Include enough samples for at least three residual degrees of freedom when estimating correlation. Supply effective library sizes to voom with `--libraries` when appropriate. The following example uses the observed totals.

```sh
java -jar omicsmatic.jar limma-tools voom --counts counts.tsv --design design.tsv --out initial
java -jar omicsmatic.jar limma-tools fit --expression initial/logcpm.tsv --weights initial/weights.tsv --design design.tsv --contrasts contrasts.tsv --block subjects.tsv --test treat --lfc 0.2630344058337938 --out paired
```

This is an ordinary first voom pass followed by blocked regression. For continuous measurements start directly from the expression matrix. Omit `--test treat --lfc ...` for moderated t tests and joint F tests. See [model inputs and output statistics](limma-fit.md). Preserve the complete feature family for variance moderation and BH adjustment.

## How the estimates are used

- With `--block`, the default is `--correlation estimate --trim 0.15`. Fit the two variance components separately for each feature in the residual subspace of the design, using the gamma iteration from statmod. As in statmod, multiply the response and fixed design by square roots of precision weights, leaving the block indicators unscaled during estimation.
- Clamp each correlation to the interval from 0.01 − 1/(largest block size − 1) through 0.99. Transform with atanh, remove the selected proportion from each tail, average, then transform back with tanh. At 0.5 use the median on the transformed scale.
- To reuse a known common correlation, pass a number such as `--correlation 0.35` and omit `--trim`. Check that the grouping and experimental design support that value. For largest size m ≥ 2, require −1/(m−1) < correlation < 1. Use `--correlation 0` for independence.
- Apply the common correlation to all features, including rows with no individual estimate. The fit whitens weighted responses and designs within each group using successive conditional means and variances. It retains the original unweighted feature means. For observation-specific weights, limma uses the common design correlation for contrasts and joint tests. Refit an important nonorthogonal contrast as a direct coefficient to assess that approximation.

## Warnings and recovery

**Check `WARNINGS.md` and `block.tsv` before interpreting the tests.** The summary includes block counts, largest size, correlation, trim and feature counts. In fixed mode and both zero fallbacks there are zero fitted correlation estimates. In estimated mode, inspect `correlations.tsv` for per-feature values and Fisher transforms.

| Status | What to do |
| --- | --- |
| SINGLETON or IN_DESIGN | The common correlation is set to zero. Check whether the pairing was lost or subject indicators already encode the block factor. |
| UNDEFINED | Check residual variation. The feature is omitted from the consensus only. If none are defined the fit fails. |
| MOMENTS or OK | A moment estimate or iterated estimate was used. |
| ITERATION_LIMIT or DAMPING_LIMIT | The last estimate is retained. Check the feature and compare to upstream limma before use. |
| Any status ending in _CLIPPED | Review the bounds, influential features and the sensitivity of the consensus to trimming. |
| SKIP3 | Restore a missing input and rerun in a new directory. |
| FAIL2 | Check sample order, blank identifiers, rank, options and positive weights. Supply complete data. Rerun in a new directory. |

Estimation requires more than one block with at least two repeat observations beyond the first observations in total. The dense spectral calculation supports up to 2,000 residual degrees of freedom. It is repeated per feature with observation weights. For larger fits estimate the correlation with the original software and provide it explicitly. Blocked weights below 1e-15, missing observations, probe duplicates and a second correlation-aware voom pass are outside this implementation. For [P034](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/) a paired comparison can use fixed subject terms. For [P021](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/) the more general dreamlet models require separate analysis.

## Verification

[Reproduce the comparison](../../tools/literature/limma_block/verify.py) with [the R controls](../../tools/literature/limma_block/reference.R), Python 3, JDK 21, R 4.6.1, limma 3.68.5 and statmod 1.5.3. If the comparison runtimes are unavailable, skip the comparison and install the pinned versions in a private R library before retrying.

```sh
python tools/literature/limma_block/verify.py --java java --jar omicsmatic.jar --rscript Rscript --out NEW_DIRECTORY
```

The [results](limma-block/RESULTS.json) cover unequal and interleaved blocks, fixed correlations of either sign, estimated correlations, weights, contrasts, trend moderation, trimming, zero fallbacks and paired tests from raw counts. The measured control reshapes R's ChickWeight observations for a numerical check. It has no omics interpretation. None of these checks replicates a published biological result.

Algorithm references include [limma duplicateCorrelation](https://github.com/bioc/limma/blob/RELEASE_3_23/R/dups.R), [gls.series](https://github.com/bioc/limma/blob/RELEASE_3_23/R/lmfit.R) and [statmod mixedModel2Fit](https://github.com/cran/statmod/blob/1.5.3/R/mixedmodel.R).
