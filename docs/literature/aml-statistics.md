# AML cohort comparisons from published counts

[R006](https://doi.org/10.1038/s41588-024-01929-x) reports two-sided Fisher tests for categorical endpoints. The [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) gives aggregate counts for three comparisons per endpoint. Tables 10 and 11 each cover early death, complete remission and relapse. Table 13 covers complete remission and relapse. Those eight endpoints give 24 published comparisons.

## Check the counts

Run the [comparison script](aml-statistics/verify.py) with Python 3 and openpyxl. It reads the public workbook in memory, verifies its SHA-256 digest and sends only four cell counts per comparison to Java.

```sh
python docs/literature/aml-statistics/verify.py --java /path/to/java --jar omicsmatic.jar --out checked.json
```

The verifier uses the totals in row 4 for early death and complete remission. For relapse it uses the complete-remission counts, consistent with the printed percentages. Within each table, the published group columns are B, C and E. The comparison pairs are B with C, B with E and C with E. To run the same operation on a tab-separated count table with columns A, B, C and D in row order, use

```sh
java -jar omicsmatic.jar study-stats fisher --input counts.tsv --counts A,B,C,D --out checked
```

The verifier separately computes the fixed-margin probabilities with integer binomial coefficients. All 24 Java results agreed within 3.1 × 10⁻¹⁴. All 24 also agreed with the printed values under the following rules. A bound is tested as written. A numeric value is compared to half a unit of its decimal precision with at least two decimal places, because the spreadsheet can discard trailing zeros. Inspect any warning, original comparison and counts before using the result.

## Scope

The authors list SAS 9.4, R 4 and TIBCO Spotfire S+ 8.2 jointly. The release does not assign these tests to individual packages. The comparison verifies the existing Java exact test. It gives no additional implementation credit for SAS or S+. Individual survival times and censoring are needed to verify the log-rank comparisons. Those are outside this count-based check. For the other R006 operations see [MuCor](mucor.md) and [SNVstory](snvstory.md).
