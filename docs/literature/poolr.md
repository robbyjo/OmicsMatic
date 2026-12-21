# poolr effective tests and GWAS cutoffs

Use `poolr meff` to estimate the effective number of correlated tests. Use `poolr threshold` when the count is already known. The dedicated `poolr r049` command evaluates the count reported by [Yan et al., AJHG, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/). These operations run in Java without R.

**R049 cannot be reconstructed from the reported count alone.** The discovery methods describe a 38-trait correlation matrix but list 18 acids, three sums and 15 ratios. The [authors’ archive](https://zenodo.org/records/15294670) describes 36 GWAS summary files. The paper and public tables omit the original correlation matrix, estimator, poolr release and matrix missing-value rule. Recover those inputs before claiming to reproduce the estimate. Do not infer the method by selecting an estimator that happens to return 18.

## Commands and inputs

Use a fresh output directory for each example. Replace the JAR and input paths with local paths. Inputs use tab-separated columns and a unique header.

```sh
java -jar omicsmatic.jar poolr meff --matrix matrix.tsv --method liji --hits discovery.tsv --out liji --no-config --no-log
java -jar omicsmatic.jar poolr meff --matrix matrix.tsv --method all --release 1.1-1 --out historical --no-config --no-log
java -jar omicsmatic.jar poolr meff --matrix matrix.tsv --method all --gao 0.95 --chen 3 --out sensitivity --no-config --no-log
java -jar omicsmatic.jar poolr meff --traits traits.tsv --missing pairwise --method galwey --out pairwise --no-config --no-log
java -jar omicsmatic.jar poolr meff --traits traits.tsv --missing complete --method nyholt --out complete --no-config --no-log
java -jar omicsmatic.jar poolr meff --eigen values.tsv --method gao --gao 0.995 --out gao --no-config --no-log
java -jar omicsmatic.jar poolr r049 --hits discovery.tsv --out published --no-config --no-log
java -jar omicsmatic.jar poolr threshold --count 13 --genome 0.05 --suggestive 0.1 --hits pgs.tsv --out corrected --no-config --no-log
```

Choose one input for `meff`.

* `--matrix` takes a square, symmetric correlation matrix with unit diagonal and finite entries in [−1, 1]. Supply a named first column of trait labels in the same order as the remaining column headers. The command does not reorder or repair a matrix.
* `--traits` takes a unique sample identifier in the first column and at least two numeric traits. Supply your intended transformations in advance. The paper describes rank-based inverse normal transformations. The command calculates Pearson correlations on your supplied scale and returns `correlations.tsv` and `observations.tsv`. By default a missing trait fails. For literal NA values, `complete` excludes rows with any missing trait and `pairwise` uses the observations shared by each pair. Inspect counts and negative eigenvalues before using the result.
* `--eigen` takes one column named `eigenvalue`. Chen requires the matrix. For eigenvalue methods `spectrum.tsv` preserves the supplied order or lists computed values in descending order.

In `effective-tests.tsv`, read the raw estimate, integer count and study threshold together. The cutoff is the genome-wide P threshold divided by the floored effective count. A nonpositive count has no usable threshold. For one analysis choose the estimator in advance. `--method all` is a sensitivity comparison and runs only methods available to that input and release.

| Method | poolr rule |
|---|---|
| nyholt | Use the sample variance of the eigenvalues in 1 + (k − 1)(1 − variance / k) for k tests. |
| liji | Add the square root of machine epsilon to absolute eigenvalues. Sum each fractional part plus one for each value at least one. |
| gao | Sort descending and take the first cumulative proportion strictly greater than `--gao` (default 0.995). |
| galwey | Set negative eigenvalues to zero for this calculation. Divide the squared sum of square roots by the sum of eigenvalues. |
| chen | Sum the reciprocals of row sums of absolute correlations raised to `--chen` (default 7). |

The native calculations follow [poolr on CRAN](https://cran.r-project.org/package=poolr) and the [archived release](https://cran.r-project.org/src/contrib/Archive/poolr/). Release 1.1-1 was available before study publication. The default 1.2-0 adds Chen. The Java command requires valid tuning ranges, 0 ≤ Gao fraction < 1 and Chen power ≥ 1. For indefinite matrices the package rules can give unusual counts. Review the original spectrum and any near-integer or cutoff warnings.

## Read the classifications

`--hits` accepts a separate results table. Supply its P column with `--p` (default `p`). The command retains the input columns, appends flags in `hits.tsv` and writes denominators and cutoffs to `hit-counts.tsv`. Each flag uses a strict decimal less-than comparison with the displayed threshold. Literal NA stays NA and is excluded from the tested count. Genome-wide and suggestive flags are inclusive of stronger associations, so never add the flag totals together.

For R049, `study_reported` uses 5 × 10⁻⁸ / 18, about 2.77778 × 10⁻⁹. The separate `study_printed` flag uses 2.8 × 10⁻⁹. They can differ for P values between the two thresholds. The 17 lead rows from Table 3 and 302 suggestive rows from [Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx) gave 17 genome-wide hits and six study-wide hits. Both study cutoffs agree with all six Table 3 footnote-a markers. Applying these thresholds separately to the 60 Table S6 sensitivity results gave 33 genome-wide and 16 study-wide rows. These are selected associations with repeated loci and models.

**Table S12 uses a separate family of comparisons.** The stated Bonferroni rule uses 13 effective traits per score. At 0.05, six of 273 raw P values pass 0.05 / 13. Twelve printed FDR values fall below 0.05. Across 13 groups of 21 traits the printed column matches a step-up calculation to within 10⁻¹⁵. Sort each group by P and take the minimum of 13 × Pⱼ / j over ranks j at or above each rank. This numerical match cannot identify the authors’ software. The last command above checks the stated rule. Read `study_supplied` for that comparison. The other two flags use the explicitly supplied reference levels 0.05 and 0.1.

## Warnings and verification

**Exit 3 (SKIP3)** indicates an unavailable input. Restore the specified file before retrying. **Exit 2 (FAIL2)** indicates invalid data, unsupported options or a failed fit. Correct the indicated problem and use a fresh output directory. Review stderr, `analysis-status.json` and `WARNINGS.md`. Early command-line errors can occur before a directory is created.

The [differential checker](../../tools/literature/poolr/compare.py) uses [R controls](../../tools/literature/poolr/oracle.R) and a [study reader](../../tools/literature/poolr/study.py). It checks both releases on the packaged GRID2IP LD matrix, synthetic 36- and 38-column matrices, missing measurements, negative and unsorted spectra, and cutoff boundaries. It checks each of 652 public rows across the three analyses. The negative controls intentionally generate R warnings.

Use Python 3.11+, Rscript and separate poolr installations with mathjaxr under `LIBS/rlib-1.1-1` and `LIBS/rlib-1.2-0`. Save the original [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/PMC13087407.1.xml) and [supplement workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx) in `REFS` under their source names. The checker verifies both hashes and uses a temporary directory.

```sh
python tools/literature/poolr/compare.py --jar omicsmatic.jar --libs LIBS --refs REFS --out comparison.json
```
