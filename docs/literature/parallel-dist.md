# Pairwise distance matrices for omics tables

`parallel-dist` runs the 41 named [parallelDist](https://cran.r-project.org/package=parallelDist) methods on rectangular numeric tables in Java. R is needed only for the optional comparison below.

**Check the unit of observation first.** Put one sample or one molecule in each row. Features must be in comparable units and in the same order across rows. Transpose a feature-by-sample table before use. A Hellinger transformation before Bray–Curtis gives a different answer from the Hellinger distance. Avoid transforming the same data twice.

## Run the command

Use the path to your packaged JAR in place of `omicsmatic.jar`. Each command writes to a new directory.

```sh
java -jar omicsmatic.jar parallel-dist --input genus.tsv --id sample --transform hellinger --method bray --threads 4 --out abundance
java -jar omicsmatic.jar parallel-dist --input counts.tsv --id sample --method binary --format both --out community
java -jar omicsmatic.jar parallel-dist --input positions.tsv --id molecule --window-size 40 --method euclidean --format matrix --out smoothed
java -jar omicsmatic.jar parallel-dist --input table.tsv --columns a,b,c --method minkowski --p 1.5 --out distances
```

Supply a tab-separated header and unique IDs. The first column supplies IDs by default. Select features explicitly with `--columns` when there are annotations. Otherwise all other columns are numeric features. The default metric is Euclidean. `--threads` defaults to at most four workers. The command limits parallel work to the available processors and independent columns of the lower triangle.

* `--format pairs` streams `pairs.tsv` by default. Each pair has the later row label, earlier column label and distance, in the same order as the R `dist` vector. With A, B, C the pairs are B/A, C/A and C/B.
* `--format matrix` writes a symmetric `matrix.tsv` with zero diagonal. `--format both` writes both files. The square format retains the lower triangle in memory. Use pairs for large inputs. The input still needs to fit in memory.
* For `--transform hellinger`, take the square root after dividing each nonnegative row by its sum with a machine-epsilon floor, following vegan 2.6. Empty rows stay zero and trigger a warning. Newer vegan releases can produce missing values on empty rows. `--transform presence` maps each nonzero entry to one.
* The P156 `--window-size W` option accepts ordered measurements and explicit `NA` values. It computes means over W consecutive features ignoring missing entries. The [released function](https://github.com/Krebslabrep/TF-chromatin/blob/ae80dad27cba8bec44fcca1ef083f13d7dcd9ef6/scripts/functions/FootprintCharter_functions/create.sliding.windows.R#L90-L104) uses n − W starts and omits the final possible start. Supply equally spaced positions, including missing positions. If you have already smoothed the rows, omit this option. The command stops on an entirely missing window. It does not perform downstream study-specific gap filling.

### Methods and options

| Group | Accepted methods |
| --- | --- |
| Numeric | `bhjattacharyya`, `bray`, `canberra`, `chord`, `cosine`, `divergence`, `euclidean`, `fJaccard`, `geodesic`, `hamming`, `hellinger`, `kullback`, `mahalanobis`, `manhattan`, `maximum`, `minkowski`, `podani`, `soergel`, `wave`, `whittaker` |
| Presence by nonzero value | `binary`, `braun-blanquet`, `dice`, `fager`, `faith`, `hamman`, `kulczynski1`, `kulczynski2`, `michael`, `mountford`, `mozley`, `ochiai`, `phi`, `russel`, `"simple matching"`, `simpson`, `stiles`, `tanimoto`, `yule`, `yule2` |
| Scalar series | `dtw` |

Method names retain the R spellings. `jaccard` and `bray-curtis` are Java aliases for `binary` and `bray`. Binary Jaccard assigns zero to two empty rows. `fJaccard` uses quantitative minima and maxima. Hamming counts unequal values and divides by row width. Canberra uses the absolute value of each sum in the denominator. When some ratios are undefined the package multiplies the sum by (k+1)/k for k defined ratios. A zero k yields NaN.

Minkowski accepts positive `--p` (default 2). Mahalanobis uses sample covariance or `--cov FILE` for an explicitly supplied matrix. Add `--inverted true` for a precision matrix. Use a square symmetric positive definite matrix with a row label column and feature labels in the same order along both axes as in the selected features.

DTW supports `--step-pattern` with symmetric1 (default), symmetric2, asymmetric, or symmetric and asymmetric with suffix P0, P05, P1 or P2. `--band` is a nonnegative integer radius. Choose `--normalize none`, `n`, `n+m` or `path.length`. Path length follows the package's traceback and requires at least two values, an unrestricted band and a pattern other than P05. Unsupported combinations fail before calculation. Multivariate lists, unequal-length series, custom C++ callbacks and abbreviated method matching are outside this Java interface.

## Warnings and recovery

**Read `analysis-status.json` and any `WARNINGS.md` before downstream analysis.** A completed calculation may retain NaN, Inf, -Inf or negative distances. Inspect zero denominators, empty samples, invalid scales and the metric assumptions before clustering. No automatic imputation or clipping is applied. Kullback, Fager and some DTW options depend on row order. The square output mirrors the lower triangle even for these methods.

* **SKIP3** means the input is missing or too few rows are available. Restore the file or supply two or more samples.
* **FAIL2** means the input or options need correction. Check duplicate IDs, selected features, missing values, covariance rank, window sizes and output folder. Retry in a fresh directory. Failed calculations publish no partial distance tables.

## Study checks

See the [catalog](catalog-20261225-r10/README.md) and [numerical results](parallel-dist/RESULTS.json). These comparisons validate the distance calculations. Ordination, spatial modeling, gap filling and k-medoids clustering remain separate operations.

* [P054](https://doi.org/10.1038/s41586-025-09794-2) reports parallelDist 0.2.6. The [genus script](https://github.com/tbnj/mfd_diversity_bac/blob/4d3a954a54c93f5a0b369cea943488b6ef4f90d6/scripts/ordination_FL16S.R#L15-L29) removes unclassified genera and uses Hellinger followed by Bray–Curtis. The control uses every hundredth sample starting with the first, 101 of 10,001 published columns, and all 30,153 classified features. The distinct nitrifier analysis reports the same operation. Its original processed matrix was unavailable for comparison.
* The [second script](https://github.com/tbnj/mfd_diversity_euk/blob/37614826028efcf76a224201b45547eae055aa09/scripts/ordination_FL18S.R#L12-L21) calls binary Jaccard despite a Bray–Curtis comment. The filtered input was unavailable. We reconstructed it from [public counts](https://zenodo.org/records/17162544) and dated sample metadata using the released selection and subsampling rules. The 363 samples at depth 6,235 retain 10,356 features under both verification environments. Matching dimensions do not establish identical subsamples.
* [P156](https://doi.org/10.1038/s41588-026-02703-x) gives no parallelDist release. The control uses 18 synthetic rows, 96 positions and 56 window averages. It checks Euclidean distances against R before clustering. The original molecular matrix was unavailable.

## Reproduce the comparisons

Use Python 3.11+ with openpyxl and an R library containing parallelDist and vegan. The [preparation script](../../tools/literature/parallel-dist/study.py) downloads pinned public inputs to a cache, checks hashes and reads only the two specified numeric archive members. Allow about 1 GiB for study files and intermediates. Downloaded scripts serve as evidence and are never executed.

```sh
python -B tools/literature/parallel-dist/study.py --cache cache --out study
Rscript --vanilla tools/literature/parallel-dist/reference.R study reference
python -B tools/literature/parallel-dist/compare.py --study study --reference reference --jar omicsmatic.jar --out comparison
```

To compare releases, run [reference.R](../../tools/literature/parallel-dist/reference.R) in each library with a different output folder, then supply both folders with repeated `--reference` arguments. The [verifier](../../tools/literature/parallel-dist/compare.py) requires identical inputs across libraries and checks pair labels, order, nonfinite classifications and finite values to relative or absolute tolerance 1e−11.

The checks used R 4.6.1 with parallelDist 0.2.6 and 0.2.7. The cited 0.2.6 Windows build required a compatible Rcpp 1.1.2. The newer library emitted R 4.6.2 build warnings. The verification libraries used vegan 2.6-10 and 2.7-8. P054 reports vegan 2.6-6.1. The Hellinger transformation was also checked against that release's source. If a dependency is unavailable, skip the optional comparison and retain the diagnostics. No R installation is required for the Java command.
