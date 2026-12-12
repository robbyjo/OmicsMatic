# Scientific tests and correlations in SciPy

OmicsMatic provides native pairwise Pearson and Spearman correlation and a version-checked adapter for seven group tests. The two commands have different input shapes.

```sh
java -jar omicsmatic.jar scipy-stats correlate --matrix observations.tsv.gz \
  --method spearman --pairs pairs.tsv --reference-version 1.10.1 --out correlations
java -jar omicsmatic.jar scipy-stats test --input measurements.tsv --groups A,B \
  --method ttest-ind --python /path/to/environment/bin/python \
  --reference-version 1.11.4 --out comparison
```

## Native correlation

Supply a UTF-8 TSV whose first column is named `sample`. Each remaining column is a uniquely named numerical feature. Each observation has a distinct sample ID. By default, the command tests each unordered pair of different features in matrix-column order. For an explicit selection, `--pairs` accepts `feature_a` and `feature_b` columns and retains row order and direction, including any requested diagonal. Alternatively, `--groups` accepts `feature` and `group` columns and tests all distinct pairs within each listed group in file order. The input and selection tables can use gzip compression.

The output `correlations.tsv` records both feature IDs, the number of observations, the coefficient and the unadjusted p-value. `--alternative` accepts `two-sided`, `less` and `greater`. Pearson uses the beta null distribution. Spearman assigns average ranks to tied values and uses SciPy’s asymptotic Student t test. When testing many pairs, the command reuses the ranked or centered column for each pair that has a common set of observations. Each test corresponds to an independent two-vector call. Record the family of comparisons separately when applying a multiple-testing correction.

**Choose the correct release.** Supported native profiles are 1.8.0, 1.10.0 and 1.10.1. The default is 1.10.1. SciPy 1.8.0 provided two-sided Pearson tests. SciPy 1.10.0 used the magnitude of the Pearson coefficient to choose its one-sided tail, which changes the result for negative correlations. Use 1.10.0 when that historical behavior is required. Choose 1.10.1 for its corrected signed one-sided alternatives. [SciPy issue 17795](https://github.com/scipy/scipy/issues/17795) · [Original-release controls](ORIGINAL.md)

**Missing or constant inputs.** Spearman accepts `--nan-policy propagate|omit|raise`. The omission path drops paired nonfinite observations and ranks the remaining values. The release-specific NaN detector can be triggered by opposite infinities. A single infinity can be ranked as an extreme value when that detector is clear. Pearson follows the release’s own handling of nonfinite observations. A constant input ordinarily gives an undefined coefficient. Two observations give a Pearson p-value of one and an undefined Spearman p-value. See `WARNINGS.md` for counts and example feature pairs with affected results.

**P009 confidence intervals.** For two-sided Pearson, `--p009-confidence 0.95` adds `ci_low` and `ci_high` using the spatial-aging authors’ notebook helper. It applies the Fisher transform and a normal quantile. The original SciPy 1.8.0 correlation call returned only the coefficient and p-value. The helper is undefined for an exactly perfect correlation. Omit the interval option to obtain the original coefficient and p-value in that case. [Authors’ analysis notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/2B_cell_type_composition_analysis.ipynb)

## Original group tests

`scipy-stats test` accepts one observation per row with header `feature`, `group`, `sample`, `value`. It runs original SciPy implementations of the Mann–Whitney U, Levene, independent and paired t, one-way ANOVA, Kruskal–Wallis and paired Wilcoxon tests. Supply the interpreter that has the requested package release. Paired tests align observations by sample identifier within each feature. [Supported parameters, versions and diagnostics](GROUP-TESTS.md)

**If a run is skipped or fails:** exit 3 identifies an unavailable input or required runtime. Restore the input, or install the named original SciPy release and pass its interpreter to `--python`. Exit 2 identifies an invalid input, option combination or original test error. Read `WARNINGS.md`, check the identified feature or group, and retry with a new output directory.

## Comparisons with published data

| Study | What was checked | Result |
|---|---|---|
| Mouse brain cell composition | Age correlations across 20 ages and 18 cell types | All 72 coefficients, p-values and interval bounds agreed within 1.0 × 10⁻¹⁵. All 50 legible rounded figure values agreed. [P009](P009.md) |
| Metabolite groups | Published ANOVA and Kruskal–Wallis results for 100 metabolites | Both test statistics and p-values agreed within 6.41 × 10⁻⁹ relative error across four SciPy versions. The paper did not specify a version. [P014](GROUP-TESTS.md) |
| Whole-blood gene expression | Same-chromosome Spearman correlations for 14,090 genes across 670 participants | All 5,647,666 coefficients matched exactly. The released multiple-testing rule reproduced all 883 deposited significant-pair fractions. Seven differed under the manuscript’s rule. [P234](P234.md) |

The catalog records 15 articles that name SciPy. These comparisons establish specific uses in three of those articles. [Complete article roles](../numerical-package-review/README.md)
