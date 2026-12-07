# CIBERSORTx single-cell reference preparation and reported fractions

## Prepare a single-cell reference

`cibersortx prepare-reference` writes a tab-delimited `reference.tsv` with genes down the rows and individual cells across the columns. The first column is `GeneSymbol`. Each remaining column header is the supplied cell's phenotype. Repeated phenotype names preserve the individual cell profiles used to build a CIBERSORTx signature. [Developer protocol, section 3.1.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695353/)

```shell
java -jar omicsmatic.jar cibersortx prepare-reference \
  --expression exprMatrix.tsv.gz --labels meta.tsv \
  --cell-column Cell --label-column WGCNAcluster \
  --classes groups.tsv --gene-id after-pipe --out cortex-reference
```

The expression input is an unlogged, nonnegative, tab-delimited genes-by-cells matrix, optionally gzip-compressed. Each expression cell ID must have one exact metadata match. Default metadata columns are `cell` and `phenotype`. An optional `source`, `phenotype` mapping selects and groups source classes. A missing or unmapped phenotype excludes that cell. The audit identifies each selection in `cells.tsv` and reports the number retained per class in `phenotypes.tsv`. Unlisted expression IDs, duplicate cell identifiers, and retained cells with zero total expression cause an error. The command warns about classes with fewer than three cells and phenotype labels containing periods, which the upstream signature builder can interpret as suffixes.

Gene names and individual expression tokens retain their original order and precision. `--gene-id after-pipe` selects the suffix after the last vertical bar, as used in the UCSC cortex-dev release. The default is `literal`. Repeated gene symbols stay in separate rows with a warning. The preparation produces the reference sample file for signature training. For a licensed signature-builder invocation see the [workflow guide](README.md).

P046 describes grouping excitatory neuron, inhibitory neuron and IPC subclusters, and using a four-population sorted bulk mixture. The public cell browser supplies detailed WGCNA labels. Exact historical subtype mappings are not available. The independent reference check selects the five literal vRG, oRG, tRG, OPC and Microglia labels and compares all 56,865 gene rows for all 376 selected cells. P046's displayed bulk fractions and historical class labels have separate study evidence. [Cell browser](https://cells.ucsc.edu/cortex-dev/) · [P046 paper](https://doi.org/10.1038/s41586-026-10987-6)

## Summarize reported mixtures

```shell
java -jar omicsmatic.jar cibersortx summarize-fractions \
  --fractions CIBERSORTx_Results.txt --p-below 0.05 \
  --groups mixture-groups.tsv --contrasts comparisons.tsv \
  --omnibus true --adjust-by cell-type --out immune-summary
```

The first column is `Mixture`, followed by reported cell abundances. The reader accepts tab-delimited or CSV data and recognizes the optional fit diagnostics `P-value` (also `P.value` or `P value`), `Correlation` and `RMSE`. Relative values use a scale of zero to one. Use `--mode absolute` for nonnegative absolute scores, including original tables with an `Absolute score` column. Rounded relative totals remain visible at their supplied precision. No row is rescaled. Empty, `NA` and `NaN` abundance fields contribute no observation to that cell type's summaries.

P148 retained samples with fit P strictly less than 0.05. `--p-below 0.05` implements that rule and requires the P column. Exactly 0.05, missing P and the released no-permutation sentinel 9999 fail this filter. Without a threshold, mixtures with unavailable diagnostic values remain eligible. [P148 immune deconvolution methods and Figure 7](https://doi.org/10.1038/s41588-026-02692-x) · [Released no-permutation output](https://github.com/omnideconv/omnideconv/blob/37fa19c0f31ebee9595882ef537a2364a405a92d/inst/test_results/cibersortx_result_small.tsv)

| Output | Contents |
| --- | --- |
| `fractions.tsv` | Retained source fields in input order, including the supplied diagnostics. |
| `mixtures.tsv` | Every sample ID, assigned group, raw P field and availability, observed total, cell count and filter status. |
| `group-summary.tsv` | N, mean, sample SD, median, minimum and maximum for each group and cell type. A single observation has undefined sample SD. |
| `contrasts.tsv` | Requested Wilcoxon W, unadjusted P, BH q, alternatives, group sizes, test method and correction family. |
| `omnibus.tsv` | Optional tie-corrected Kruskal–Wallis statistic, degrees of freedom and chi-square P for each cell type. |

The group table has columns `mixture` and `group`. Without it, retained samples form one descriptive group. The optional contrast table has `first`, `second` and `alternative`, with `greater` meaning higher abundance in the first group, `less` meaning lower, and `two.sided` for differences in either direction. The rank-sum test uses the untied exact distribution when both groups contain fewer than 50 observations. Other cases use average ranks, tie-adjusted variance and a continuity correction. Undefined tests report `NA`. The command adjusts finite P-values across the specified comparisons within cell type by default. Use `--adjust-by contrast` to correct across cell types for each specified group comparison.

The independent whole-blood benchmark uses the authors' complete LM22 fraction table, 29 mixture IDs and published cell-type summaries. Their affected-status analysis uses one two-sided comparison per cell type with BH across cell types. P148 Figure 7a describes one-sided comparisons. Supply the contrasts, their direction and the intended family for each analysis. [Whole-blood analysis script](https://github.com/uab-cgds-worthey/mecfs-cohort-analysis/blob/8b8d8db6ed44ea1978173db6cdaa71a1b914ad1d/dge-analysis/analysis/deconvolution.Rmd) · [Native comparison](NATIVE-COMPARISON.json) · [Reference recovery](NATIVE-REFERENCES.json)

The complete reference comparison matched 21,381,240 ordered expression values and every retained cell total. Across the 29 blood mixtures, the 176 published group means and sample standard deviations differed by at most 5.56 × 10⁻¹⁷. All 22 published Wilcoxon P-values matched, and the largest BH-adjusted difference was 1.12 × 10⁻¹⁶. Independent R comparisons covered another set of 1,012 directed or two-sided contrast rows and 44 omnibus rows, with maximum absolute error 6.30 × 10⁻¹⁴ across statistics and probabilities. [Numerical receipt](NATIVE-COMPARISON.json)
