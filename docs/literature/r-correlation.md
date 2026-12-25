# Pearson and Spearman tests in Java

Use `r-stats cor` to test aligned pairs of values, repeat a test by group, or compare one column with every feature in a matrix. It reads tab-separated text, optionally gzip compressed. The Java command runs without R.

## Test paired values

Save the following tab-separated example as `pairs.tsv`. The measurements are synthetic.

```tsv
study	stage	value
A	0	4
A	1	7
A	1	5
A	2	9
B	0	8
B	1	7
B	2	4
B	3	NA
B	4	6
```

```sh
java -jar omicsmatic.jar r-stats cor --input pairs.tsv --x stage --y value --group study --method spearman --exact false --out by-study
```

The table `by-study/correlations.tsv` contains the two studies in order of first appearance. A has four complete pairs and a tie. B has four complete pairs and one omission. Omit `--group` to fit a single test. Each input row must already pair the same observation on both axes.

## Screen an expression matrix

Use one row per condition or sample. Supply a unique sample column and numeric features. Replace `--y` and `--group` with `--screen-id`.

```sh
java -jar omicsmatic.jar r-stats cor --input expression.tsv.gz --screen-id sample_id --x OLR1 --method pearson --out olr1
```

The output preserves column order. The `group` field names the feature compared with OLR1. The self-comparison is included for inspection. **P values are unadjusted.** Before discovery analysis, define the testing family, remove self-comparisons and account for multiple testing. For prepared families, see [r-stats p-adjust](../r-stats.md). Correlation tests assume independent pairs. Repeated measures need an appropriate model.

## Read the results

- `n` counts complete pairs. Blank, `NA` and `NaN` values remove a pair before ranking. `omitted` counts the dropped pairs in that test.
- `estimate` is Pearson r or Spearman rho. `statistic` is Pearson t or Spearman S. `p` uses `--alternative two.sided` by default. Choose `less` or `greater` for a directional hypothesis.
- Pearson tests require three complete observations. From four observations, `lower` and `upper` use Fisher's transformation with `--confidence 0.95` by default. Supply a confidence level strictly between zero and one. Perfect correlation can yield an infinite t statistic.
- Spearman tests use average ranks. `--exact auto` and `--exact true` follow R 4.6.1. With distinct observations, `PERMUTATION` uses the full permutation distribution for 2 through 9 pairs. `AS89` uses an Edgeworth approximation for 10 through 1,290. Larger samples, ties or `--exact false` use `SPEARMAN_T`. The `ties` column applies to Spearman only. No continuity correction is applied. For Kendall tests use [cor-original](../r-stats.md). [R documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/cor.test.html) · [AS 89](https://doi.org/10.2307/2347111) · [R implementation](https://svn.r-project.org/R/tags/R-4-6-1/src/library/stats/src/prho.c)

**Check stderr and WARNINGS.md.** For `CONSTANT`, verify variation in both columns. For `NO_DF`, only two pairs remain for the t approximation. These cases leave P undefined. A missing file skips analysis with exit 3. Restore the indicated input. Exit 2 rejects inconsistent rows, duplicate matrix sample IDs, invalid numeric fields, infinite values, incompatible options or too few complete pairs in any test. Correct the data or options and rerun into a fresh directory. No partial results table is admitted after either failure.

## Evidence from the catalog

| Study | Relevant analysis | What was checked |
|---|---|---|
| [P087 liver atlas](https://doi.org/10.1038/s41588-026-02774-w) | The authors disabled exact Spearman inference for OLR1 against fibrosis stage in MASLD and PSC. They used Pearson correlations for Fig. 7a and b. | The stage comparison has a synthetic check. The two Pearson screens use public expression measurements. |
| [R002 splicing QTLs](https://doi.org/10.1038/s41588-024-01872-x) | The study used Spearman correlation for effect-size concordance and a dose–response analysis. | The default and explicit Spearman options were checked against R. The study's Storey correction is separate. |
| [P010 time course](https://doi.org/10.1038/s41586-025-09873-4) | Pearson tests related cell-type abundance to time. | The Pearson test was verified on paired controls. The longitudinal cohort was not refitted. |

For P087, the [authors' scripts](https://zenodo.org/records/21997255) describe how to process [GSE47189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47189). The check normalizes 47,463 probes across 384 arrays, retains 314 monocyte or macrophage arrays, takes the maximum probe value per gene within each array and pools replicates by median. The reconstructed table has 19,262 genes and 67 conditions. Each of the 38,524 Java coefficients matched R's `cor` on this common input within 2.3 × 10⁻¹⁶. This compares computations on a reconstruction. The authors' complete precomputed correlation CSV and the individual fibrosis-stage pairs were unavailable in the reviewed files.

[Validation record](r-correlation/RESULTS.json) · [Comparison code](../../tools/literature/r_correlation/check.py) · [Original reference metadata](gsva/P087-STUDY.json)

## Reproduce the comparisons

Use Python 3.11 or newer, R 4.6.1 with limma 3.68.5 and statmod, and Java 17 or newer. Only the independent checks require Python and R. The earlier GSVA preparation used limma 3.68.1. The current comparison uses 3.68.5 on both sides. Put the pinned series matrix, GPL6947 annotation and author archive in one directory using the filenames in the reference metadata. The verifier checks all three digests. It reads the authors' script for provenance without executing downloaded code.

```sh
python tools/literature/r_correlation/check.py --jar omicsmatic.jar --sources references --out verification
```

The check also runs 69 grouped cases against `stats::cor.test`, including ties, missing pairs, one-sided limits, perfect and constant inputs, and the sample-size boundaries. It tests that missing and malformed inputs produce warnings and no results table. See [the main R stats guide](../r-stats.md) for original-runtime workflows.
