# RE2C and Lin–Sullivan meta-analysis

Use `re2c lin-sullivan` to combine allele-aligned GWAS effects when cohorts share participants. The multiple sclerosis study cataloged as P123 used this fixed-effect method in RE2C v1.06 for two overlapping European datasets. The original R driver is also available for analyses that require the RE2C heterogeneous-effects statistic and its calibration tables. [P123](https://doi.org/10.1038/s41588-026-02741-5) · [RE2C methods](https://doi.org/10.1093/bioinformatics/btx242) · [Upstream revision](https://github.com/cuelee/RE2C/tree/67d2999bbb775e6a69748788ac01b7dfa60243be)

## Run a fixed-effect analysis

The first column is the variant ID. Each study contributes two adjacent columns, effect then standard error. Use the same study order in the correlation matrix. Harmonize alleles, genome build, phenotype and effect scale before pooling. For case-control log odds ratios, supply the log odds ratio and its standard error on the log scale. An optional header begins with `variant`, `variant_id`, `id`, `marker`, `SNP` or `rsID`. The command accepts whitespace-delimited plain text or gzip files with a `.gz` suffix.

```text
variant beta_A se_A beta_B se_B
example_1 0.12 0.04 0.08 0.03
example_2 -0.10 0.06 NA NA
```

For a sampling-error correlation of 0.2, supply this headerless matrix.

```text
1 0.2
0.2 1
```

```sh
java -jar omicsmatic.jar re2c lin-sullivan --input effects.tsv --correlation matrix.tsv --out ls-run
```

For each variant Java selects the studies with complete beta/SE pairs and the corresponding correlation submatrix. Given sampling-error correlation R and diagonal matrix D of standard errors, the sampling covariance is V = D R D. The pooled variance is `1 / sum(inv(V))`. The weights are the row sums of `inv(V)` multiplied by the pooled variance. Strong overlap can give a study negative weight. The implementation streams variants and reuses Cholesky factorizations for recurring sets of observed studies. [Lin and Sullivan](https://doi.org/10.1016/j.ajhg.2009.11.001)

`results.tsv` records the number of contributing studies, signed pooled effect, variance, standard error, Z, two-sided association P, generalized Cochran Q, degrees of freedom and upper-tail heterogeneity P. **Upstream v1.06 prints the pooled variance rounded to two decimals under the name `LSse`.** Its `LSs` is the pooled effect rounded to two decimals. Java reports full-precision `variance` and `se`. The original command preserves the upstream labels. [Original estimator](https://github.com/cuelee/RE2C/blob/67d2999bbb775e6a69748788ac01b7dfa60243be/R/LS.R)

## Calculate a correlation from case/control overlap

```sh
java -jar omicsmatic.jar re2c overlap-correlation --studies studies.tsv --overlap shared.tsv --out overlap-run
java -jar omicsmatic.jar re2c lin-sullivan --input effects.tsv --correlation overlap-run/correlation.tsv --out shared-run
```

`studies.tsv` has the header `study cases controls`. Its row order defines the matrix order. `shared.tsv` has the header `study1 study2 shared_cases shared_controls`. Each pair must appear once, including explicit zero counts for disjoint studies. This approximation assumes shared people have concordant case/control classifications in both studies. If that assumption does not hold, supply a separately justified sampling-error matrix. `study-order.tsv` records the order and sample counts. [Original overlap example](https://github.com/cuelee/RE2C/blob/67d2999bbb775e6a69748788ac01b7dfa60243be/R/LS-cor.R)

## Numerical validation

Across 1,920 software-control variants, the native effect and variance matched the two original rounded fields in all 1,920 cases. Checks covered independent studies, positive correlation, mixed-sign correlations, near-collinearity and incomplete study sets. The largest absolute difference in pooled beta against a separate dense R solve was 3.98 × 10⁻¹³. The original R and Java association tails both reached zero for 301 large test statistics in the near-collinear scenario. [Comparison and bounds](NATIVE-COMPARISON.json) · [Reproducible R script](../../../tools/literature/re2c/native_compare.R)

P123 supplied enough public information to reconstruct two overlapping-cohort estimates for 20 of 22 novel signals, using the published rounded estimates and an inferred overlap correlation of 0.113519. Accounting for overlap increased the standard error at all 20. The exact input correlation and unrounded cohort effects used by the authors remain necessary for an exact replay. Independent checks used published Alzheimer’s/Parkinson’s and rheumatoid arthritis/type 1 diabetes analyses with shared controls. [P123 public data and reconstruction](PAPERS.md) · [Independent GWAS comparisons](REVIEW.md)

## Warnings and recovery

- **Overlapping cohorts need a correlation matrix.** Omitting `--correlation` assumes independence and produces a warning. Supply your sampling-error matrix and rerun in a fresh output directory.
- **At least two studies must contribute to a pooled estimate.** Use `NA NA` for a missing study. Inspect `excluded.tsv` for each insufficient row. A single missing field, a nonpositive SE or an invalid matrix fails the native analysis.
- **Exit 3 indicates a missing prerequisite.** Restore the named input, source or R dependency and rerun. **Exit 2 indicates invalid input or execution failure.** Check the named row, study order, counts, matrix and upstream runtime. Read the run's `WARNINGS.md` and `analysis-status.json`, then choose a new `--out` directory.
- **Rounded public estimates and inferred participant overlaps limit a study reconstruction.** Consult the paper record for the data actually available. [Study evidence](PAPERS.md)

[Original software and setup](ORIGINAL.md) · [Packaged build](BUILD.json)
