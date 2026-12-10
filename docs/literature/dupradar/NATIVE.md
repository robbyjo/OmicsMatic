# Gene-level RNA-seq duplication and expression

`dupradar rates` calculates the 14 per-gene fields returned by `analyzeDuprates` from its four count sets and two library totals. `dupradar fit` calculates `duprateExpFit` from that matrix or from an original R export. P182 jointly credits Picard and dupRadar during duplicate processing. The paper gives neither a dupRadar version nor individual commands. The native commands start from counts or rates; the original BAM workflow accepts alignments in which duplicates have already been flagged. [P182 source role](../isotwas/STUDY-ROLES.md)

```console
java -jar omicsmatic-0.4.1.jar dupradar rates --counts counts.tsv --mapped-multi 2000 --mapped-unique 2000 --out rates-run
java -jar omicsmatic-0.4.1.jar dupradar fit --rates rates-run/rates.tsv --out model-run
```

Replace the example library totals with the measured values. In each unfiltered featureCounts call, sum all assignment-status counts except `Unassigned_Unmapped`. Mapped reads or fragments that missed the annotation contribute to that denominator. Use the same annotation, multimapping, strand and paired-end settings for the four counts as in the upstream run. Repeated counts summed over genes cannot supply an exact mapped-library denominator.

**Count input.** Supply a tab-separated file, optionally gzip-compressed, with one row per unique gene and the following named columns. A full exported `analyzeDuprates` matrix is also accepted. Java recomputes the derived fields.

| Column | Meaning |
| --- | --- |
| `ID`, `geneLength` | Gene ID and featureCounts annotation length in bases. For exon-to-gene counting this is the aggregated feature length. |
| `allCountsMulti`, `filteredCountsMulti` | Counts including multimappers, with duplicate-marked alignments allowed and then excluded. |
| `allCounts`, `filteredCounts` | Corresponding counts excluding multimappers. |

For each count set, the duplicate count equals the unfiltered count minus its filtered count. Duplication rate is that difference divided by the unfiltered count. RPK is unfiltered count × (1,000 / gene length). RPKM is RPK × (1,000,000 / mapped total). The output preserves input order, fractional counts and zero-count genes. A gene with zero unfiltered counts has a `NaN` duplication rate. `PKMMulti` is the actual output header for multimapper-inclusive RPKM in the tested releases; the stored package demonstration matrices use `RPKMMulti` for that column.

**Expression fit.** The original model fits `dupRate ~ log10(RPK)` using a binomial logit link and unit weight per complete gene. Read counts do not multiply a gene’s weight. The intercept and slope returned by dupRadar are the exponentiated model coefficients. The intercept is the fitted duplication *odds* at RPK 1. The slope is an odds multiplier per tenfold increase in RPK. To calculate fitted duplication probability, use the inverse logit of `log_intercept + log_slope × log10(RPK)`. The project’s R-style two-column weighted QR and working binomial regression also support its SnapATAC link models.

`fit.tsv` reports both coefficient scales, complete and total gene counts, rank, iterations, convergence and deviance. `fitted.tsv` joins each fitted probability to its original one-based data-row number and ID. The R model drops rows with missing rate or missing transformed expression. A zero-RPK row with a defined rate gives a nonfinite predictor and fails the fit. A constant predictor retains the estimable intercept and an `NA` slope. When the 25-iteration limit is reached, the table retains the final coefficients and marks convergence false. Completely zero or completely one responses can yield finite iteration values even though the maximum-likelihood intercept is unbounded. Inspect `WARNINGS.md` for these conditions before interpreting the fit.

**If an analysis is skipped or fails**, restore the input named in the SKIP3 warning. For FAIL2, verify the TSV header, paired count sets, mapped totals, gene lengths and number of complete genes. An empty model can indicate incompatible strandedness or no unique reads in the selected genes. Neither command can distinguish optical from other duplicates using the count table alone.

**Verification.** Against dupRadar 1.36.0 and 1.44.0, Java matched all 468 numeric cells in the six public GM12878 gene-count tables across three strand settings, including 46 undefined rates. The direct fits and Java also agreed on the package’s stored 23,228-gene examples. Across all ordinary converged controls, the maximum scaled difference in fit statistics was 8.22 × 10⁻¹⁵. In the all-duplicate control, both engines produced the same deviance and essentially identical fitted probabilities. Their near-zero log slopes differed by 2.88 × 10⁻⁷ in opposite directions; the constant response has no finite maximum-likelihood intercept. A separate run confirmed that SnapATAC link tables and its aliased-predictor diagnostic remained byte-identical after sharing the numerical routine.

[Final package numerical comparison](NATIVE-FINAL.json) · [Final SnapATAC regression check](SNAPATAC-FINAL.json) · [Original functions and user guide](https://bioconductor.org/packages/dupRadar) · [Source of the 14-column matrix](https://github.com/ssayols/dupRadar/blob/master/R/analyzeDuprates.R) · [Original logistic fit](https://github.com/ssayols/dupRadar/blob/master/R/duprateExpFit.R)
