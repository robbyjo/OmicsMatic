# Test and screen LDSC estimates

`ldsc-tools inference` works offline on prepared GWAS results. Choose the profile that matches the study design. The command does not fit the original GWAS or structural equation model. Use the existing [calibration workflow](ldsc-calibration.md) for cohort-specific inflation corrections.

**Check `analysis-status.json` and `WARNINGS.md` before using a result.** Exit 3 (SKIP3) means a required input or confirmation of complete data is missing. Restore the file or the full set of tests. Exit 2 (FAIL2) means correct the reported input, numeric or model problem. Retry in a fresh directory. Exit 0 can include `SKIP` rows. Read each decision and reason. A missing comparison gives no evidence for or against the null.

Use tab-separated UTF-8 files, optionally gzipped. Keep the required column names, assign each row a unique `ID`, and avoid whitespace in identifiers. Use `NA`, `.` or `-` for missing numeric values. Provide positive standard errors. Do not convert an unavailable value to zero. The `manifest.yaml` file records the input hashes and options.

## Start with multivariate LDSC matrices

The [matrix workflow](ldsc-matrices.md) accepts raw S and V files with a mapping TSV for the P131 screen and the P140 delta approximation. Review the exported `prepared.tsv` and the contrast directions. To check published values use the study tables with `--input` as shown below.

## P131 · Select traits before estimating latent factors

Save as `traits.tsv`. These values and all command examples below are synthetic.

```tsv
ID	H2_Z	COV_P
t1	8	0.020
t2	7	0.010
t3	9	0.025
t4	4	0.001
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p131 --input traits.tsv --complete true --out trait-screen
```

Use the entire candidate set before either screen. The primary rule requires heritability Z > 7, then genetic covariance P < 0.05 divided by the number passing the Z cutoff. Only t1 passes. The sensitivity rule uses Z > 4 and recalculates the denominator. Only t2 passes. Boundary equality fails each strict test. A missing Z makes the denominator unknown. A missing covariance P does not remove an otherwise eligible trait from the denominator.

The [study](https://www.nature.com/articles/s41588-026-02735-3) uses the heritability Z and covariance P in [ST1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM4_ESM.xlsx), H3:H31 and K3:K31. Use the reported Z because dividing the rounded estimates can change it. Column L is genetic correlation. Of 29 traits, 19 pass the primary Z cutoff and 16 remain after correction, matching the authors’ exclusion labels. The sensitivity analysis retains 20 of 27 eligible traits. Keep its results separate from the primary screen.

## P140 · Test the change in heritability after adjustment

Save as `ratios.tsv`. Use each fitted ratio and its own standard error.

```tsv
ID	FAMILY	RATIO	SE
first	all	0.8	0.1
second	all	1.0	0.15
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p140 --input ratios.tsv --out ratio-screen
java -jar omicsmatic.jar ldsc-tools inference --profile p140 --input ratios.tsv --adjustment bh-computed --complete true --out ratio-sensitivity
```

The [authors’ script](https://zenodo.org/records/15584414) tests the ratio against one with χ²₁ = ((1 − ratio)/SE)². It calls R’s FDR adjustment on one P value at a time. The default `scalar` setting reproduces that result. **It provides no correction across tests.** The first synthetic row has P ≈ 0.0455. The second command groups the two tests for a separate Benjamini–Hochberg (BH) analysis. Its first adjusted P is ≈ 0.0910.

All 20 printed P values equal the adjusted column in [Table 17](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695639.1/41588_2025_2391_MOESM4_ESM.xlsx). One falls below 0.05. None do when all 20 are pooled for BH. Seven ratios (rows 6, 7, 12, 14, 15, 18 and 19) cannot be recovered by dividing the corresponding Table 16 estimates even allowing for their displayed precision. Use the fitted [study](https://www.nature.com/articles/s41588-025-02391-z) estimates for replication.

For a **separate delta-method analysis** with known sampling covariance, save as `dependent.tsv`.

```tsv
ID	FAMILY	ADJUSTED_H2	ADJUSTED_SE	BASE_H2	BASE_SE	COV
model1	all	0.4	0.08	0.5	0.1	0.004
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p140-delta --input dependent.tsv --out dependent
```

With estimates a and b, ratio r = a/b and sampling covariance v, the delta SE is √(SEₐ² + r² SEᵦ² − 2rv) / |b|. The example gives r = 0.8, SE = 0.16 and Z = 1.25. The covariance is between the **fitted heritability estimates**. A genetic covariance between traits does not provide it. Missing covariance, zero baseline or zero derived SE skips the comparison. Reject covariance outside the valid variance bounds. Inspect the denominator before relying on a linear approximation near zero.

## R040 · Test heritability and genetic correlation

Save as `estimates.tsv`. Keep the printed precision of the source fields.

```tsv
ID	FAMILY	TEST	ESTIMATE	SE	REPORTED_P	REPORTED_FDR
traitA	study1	h2	-0.200	0.100	0.977	0.977
traitB	study1	ratio	0.200	0.100	0.0228	0.0456
pair1	study2	rg	-0.600	0.200	0.00270	0.010
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile r040 --input estimates.tsv --out study-tests
```

The upper normal tail tests heritability (`h2`) and interaction-to-marginal heritability ratio (`ratio`) against zero. For genetic correlations (`rg`) use both tails. The negative heritability estimate has a large P. The negative correlation has a small P. The default `reported` decision uses the authors’ FDR < 0.05. Read the original columns alongside Z, computed P, −log₁₀ P, adjusted value, source and decision in `decisions.tsv`. A missing reported FDR leaves the decision open.

For a complete set only, `--adjustment bh-reported --complete true` uses printed P and `--adjustment bh-computed --complete true` uses recalculated P. Define each `FAMILY` explicitly. Missing probabilities prevent adjustment of the entire affected family. Do not remove nonsignificant tests or reduce the denominator. Confirm the correct families before interpreting FDR.

The [paper](https://www.nature.com/articles/s41586-025-10054-6) and [Tables S21 and S22](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) give 1,128 and 49 tests respectively. Grouping S21 by cohort and test section (47 aggregate, 47 ratio and 470 individual terms per cohort) reproduces the reported threshold decisions using BH on printed P. Include marginal terms before selecting interactions. **S22 lists significant results only.** Keep its reported FDR. The 11 correlations outside [−1, 1] are retained with a warning.

`PRECISION` checks if intervals of half a last-place unit in the estimate, SE and reported P could explain their difference. A conflict calls for the original unrounded values. S22 rows 7, 11–15, 38 and 41 conflict. A separate four-decimal sensitivity check accommodates them, without changing their input values. A compatible interval cannot establish exact equality.

## P203 · Audit enrichment and test independent replicates

Save as `enrichment.tsv` and `replicates.tsv`.

```tsv
ID	FAMILY	GROUP	PROP_SNPS	PROP_H2	ENRICHMENT
first	gwas1	a	0.25	0.25	1
second	gwas1	b	0.25	0.5	2
```

```tsv
FAMILY	GROUP	REPLICATE	ENRICHMENT
gwas1	a	u	0
gwas1	a	v	1
gwas1	a	w	2
gwas1	b	x	1
gwas1	b	y	3
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p203 --input enrichment.tsv --out audit
java -jar omicsmatic.jar ldsc-tools inference --profile p203 --input enrichment.tsv --replicates replicates.tsv --out comparison
```

The first command verifies the enrichment ratios in `audit.tsv` and skips the Welch comparison. The second produces a two-sided Welch test in `welch.tsv`. The first group in replicate order minus the second gives a difference of −1 here. Use exactly two comparison groups per GWAS, at least two independent observations per group and unique replicate IDs across both groups. Extra groups can be audited. Check that replicate values belong to that GWAS and match the intended comparison. SNP counts, correlated jackknife rows and SEs of heritability fractions cannot stand in for independent replicates.

[Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568756.1/mmc2.xlsx) gives six summaries. Five agree with the ratio of heritability fraction to SNP fraction within 10⁻⁷ absolute error. For row 5 the reported value is about 1.009 and the ratio is about 2.009. Preserve both and resolve the discrepancy before comparing that group. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/) reports Welch tests but the workbook lacks replicate data. Both original tests remain skipped.

## Reproduce the checks

Use a new directory, Java 17 or later, Python 3.11 or later and base R with Rscript. The developer check reads four hash-pinned public workbooks and one archived script in memory. Internet access is required for this comparison. The analysis command itself needs only Java and the input tables.

```sh
python tools/literature/ldsc_inference/check.py --jar omicsmatic.jar --out fresh-check
```

Inspect `comparison.json` and the per-study directories. The checks cover the published rows, the two BH comparisons, 720 simulated dependent ratios and two synthetic Welch tests. Python and R evaluate the formulas independently of Java. This tests inference from prepared estimates. Full cohort fits require the original inputs and settings.
