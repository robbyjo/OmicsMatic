# Native GeneOverlap comparison

The Java pair calculation was compared with installed Bioconductor GeneOverlap 1.34.0 and 1.50.0 on R 4.6.2, and with archived 0.99.3 on R 4.1.3. P085 reports 1.34.0. P228 names the package without an edition. R046 reports 0.99.0 and a background of 18,485 genes. The archived 0.99.3 comparison covers a different edition from the one R046 names. [P085 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631771/) · [P228 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) · [R046 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/)

## What is compared

Both lists contain character identifiers. Duplicate identifiers keep their first position, missing values are dropped, and the empty string and literal `NA` remain identifiers. The intersection follows list A order. The union adds new identifiers from B after those from A. An integer background smaller than the union fails the original constructor. In the CLI, an optional `missing` column explicitly distinguishes missing genes from other strings. [Original constructor](https://github.com/bioc/GeneOverlap/blob/RELEASE_3_16/R/AllClasses.R)

| Rows by B, columns by A | Outside A | Inside A |
| --- | ---: | ---: |
| Outside B | Background minus union | A only |
| Inside B | B only | Intersection |

The P value is the inclusive upper hypergeometric tail from `fisher.test(alternative="greater")`. The odds ratio is R's fixed-margin conditional maximum-likelihood estimate with its default root tolerance. An odds ratio of zero can occur when the margins make the observed overlap the sole possible outcome. The Jaccard index is zero for an empty union. The tests retain infinite odds, finite estimates at root-tolerance boundaries, and exact zero output when the floating-point P value underflows. [Original statistical test](https://github.com/bioc/GeneOverlap/blob/RELEASE_3_16/R/GeneOverlap-methods.R)

Across 416 fixtures, all three working original installations returned 414 completed comparisons and rejected the same two invalid backgrounds. The 330 small fixtures enumerate every nonnegative 2-by-2 table with total 0 through 7. Additional fixtures cover ordered UTF-8 labels, empty and missing lists, unbalanced tables, a sparse universe over two billion and a one-sided P value below floating-point range. Across all successful cases, membership order, cell counts, Jaccard values and finite/infinite classifications agreed. The largest relative differences were 2.42 × 10⁻¹⁴ for P values and 5.52 × 10⁻¹³ for finite conditional odds.

With 0.99.3 installed on R 4.6.2, its constructor additionally rejected 378 fixtures with multiple distinct genes in a list. That release's validity check passes a vector to `&&`. The original 0.99.3 comparison above uses R 4.1.3, which accepts that historical check. [Archived 0.99.3 constructor](https://github.com/bioc/GeneOverlap/blob/dd76c5f895/R/AllClasses.R)

For independent self and rectangular matrices, the comparison uses the original `newGOM` and `getMatrix` for P values, odds ratios, Jaccard indices, intersection counts and union counts. Self mode retains placeholders in the five wide matrices. Multiple-testing correction uses the upper triangle including the diagonal of this shifted matrix. That corresponds to each distinct unordered pair once. The Java comparison checks all eight names in `stats::p.adjust.methods`, including the `fdr` alias, using matrices with tied and zero P values. The original heatmap applies BH when its adjustment option is enabled. [Matrix accessors](https://github.com/bioc/GeneOverlap/blob/RELEASE_3_16/R/GeneOverlapMatrix-accessors.R) · [Original heatmap](https://github.com/bioc/GeneOverlap/blob/RELEASE_3_16/R/GeneOverlapMatrix-methods.R)

## Reproduce with synthetic sets

Run from this directory with an installed GeneOverlap release, Java on PATH and Python 3.10 or later. The first argument to the R script is a new output directory. The Python script compares files produced by the packaged CLI to the R reference. Omitting `--pairs` runs only the 16 matrix comparisons.

```sh
Rscript --vanilla native_oracle.R geneoverlap-reference
python compare_matrices.py /path/to/omicsmatic.jar geneoverlap-reference --pairs --jobs 4
```

The R script writes the unrounded statistics and records the R and GeneOverlap versions. For running time, each pair is a separate CLI process and `--jobs` limits how many run concurrently. All inputs are generated synthetic identifiers.
