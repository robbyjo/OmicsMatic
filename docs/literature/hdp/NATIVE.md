# Posterior signature profiles and exposures

Use `hdp summarize` on aligned component counts from an original `hdp_extract_components` result. The category table describes each component's distribution over mutation categories. The DP table describes the mixture of components in each Dirichlet-process node. A leaf node can represent a biological sample. A parent node can have zero assigned counts throughout. [Original extraction and summary calculation, steps 7–8](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/R/hdp_extract_components.R#L398-L465)

```sh
java -jar omicsmatic.jar hdp summarize \
  --category-counts category-counts.tsv.gz --dp-counts dp-counts.tsv.gz \
  --out posterior-summary
```

The input files are tab-delimited, with one block of consecutive draws per component or DP. The category header starts with `component` and `draw`, followed by category names in source order. A block contains the rows of one `comp_categ_counts(x)[[component]]` matrix. The DP header starts with `dp` and `draw`, followed by the names of those same components in the same order. A DP block contains the rows of one `comp_dp_counts(x)[[dp]]` matrix. Every block starts at draw 1 and contains the same number of draws. Keep component `0` first and retain all original aligned component labels, including prior-associated labels. Raw, independently numbered clusters from individual draws require original extraction before use.

The two tables accept finite nonnegative counts and explicit `NA` or `NaN`. Gzip-compressed files use the `.gz` extension. A zero-count row has undefined proportions at that draw. For an individual missing value in a positive-mass row, the denominator sums the observed counts and the missing proportion stays undefined.

| File | Rows and values |
|---|---|
| `category-distributions.tsv` | Every component and category, with `valid_draws`, posterior `mean`, `lower95` and `upper95`. |
| `dp-distributions.tsv` | Every DP and component, with the same posterior statistics. |
| `summary.tsv` | Draw count, extracted component count excluding component `0`, and `proportion_explained`. |

Each draw is normalized separately. The mean uses finite proportions, so a draw with twice the mutation count has the same weight as another informative draw. At least two finite observations are required for interval limits. For each column, the calculation sorts these observations, rounds 95% of their number to the nearest even integer at a tie, and clamps the index gap between one and the number of observations minus one. It reports the endpoints of the first narrowest interval with that gap, rounded to four decimal places. Keep `NaN` means or limits when a component or node lacks information. [coda's HPD calculation](https://github.com/cran/coda/blob/master/R/HPDinterval.R)

The explained proportion uses total category counts. It subtracts component zero's mean count mass divided by all components' mean count mass from one, then rounds to three decimal places. This denominator includes all counts in the supplied aligned category matrices. Interpret analyses with pseudo-samples or informative priors using the original study's model design. [Extraction source](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/R/hdp_extract_components.R#L452-L465)
