# Duplication by gene expression

Below median expression, the duplicate-read fractions for the two ENCODE matrices bundled with dupRadar were **11.4%** for `dm` and **55.5%** for `dm.bad`. At the upper endpoint of the expression range the corresponding fractions were 64.6% and 66.9%. [Numerical comparison](EXPRESSION-FINAL.json) · [Bioconductor vignette](https://bioconductor.org/packages/release/bioc/vignettes/dupRadar/inst/doc/dupRadar.html)

```sh
java -jar omicsmatic-0.4.1.jar dupradar expression-bins --rates qc/rates.tsv --out bins
java -jar omicsmatic-0.4.1.jar dupradar expression-bins --rates qc/rates.tsv --upper 0.5,1 --width 0.5 --out halves
```

Provide a plain or gzip-compressed tab-delimited table and a new output directory. Fractional feature counts and R row-name columns are supported. Required columns are `ID`, `RPK` (uniquely mapped reads per kilobase), `dupRate`, `dupsPerId` and `allCounts`. Defaults give 20 five-percent intervals. Supply upper probabilities and a common width for other intervals. [Generate rates in Java](NATIVE.md) · [Count from a BAM](ORIGINAL.md)

- **bins.tsv** reports the R type-7 quantile cutoffs, gene count, mean RPK rounded to one decimal, and totals for duplicates and all reads below the upper cutoff. Their ratio gives the cumulative duplicate-read fraction.
- **members.tsv** gives each input row, gene ID, RPK and duplication fraction in its original order within each bin. Bins include their lower bound and exclude their upper bound. Genes tied at the maximum fall outside the last bin, following dupRadar.
- **WARNINGS.md** reports empty bins and zero cumulative read totals. Undefined means or fractions appear as `NaN`. Repeated cutoffs are common when many genes have zero expression. For SKIP3, restore the missing input. For FAIL2, correct the reported column, row or probability before rerunning in a new output directory.

The Java results matched original dupRadar 1.36.0 and 1.44.0 for both ENCODE matrices. All 20 summaries and 23,227 ordered memberships per comparison agreed, including undefined values. Each matrix contains 23,228 genes. [Restore original data](ORIGINAL-REFERENCES.json) · [R calculation](../../../tools/literature/dupradar/encode_reference.R) · [Packaged comparison](../../../tools/literature/dupradar/compare_expression_bins.py)
