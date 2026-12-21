# Calibrate GWAS summary statistics by cohort

Use `ldsc-tools calibrate` to fit an LD score regression intercept or apply a documented one, then adjust association statistics in Java. Each `ANALYSIS` identifies one cohort, ancestry, phenotype and model. Supply uncorrected statistics. Verify that the reference matches the study before pooling results. A second round of genomic control can invalidate the inference.

**Read `WARNINGS.md` and `analysis-status.json` first.** Exit 3 (SKIP3) means a file or required panel is unavailable. Restore it from an authorized source. Exit 2 (FAIL2) means correct the named problem, such as duplicate panel markers, an invalid SE or a singular jackknife. Use a new output directory after either failure. Even with exit 0, count the `OK` targets. A row marked `SKIP` has no adjusted test. Check `Reason`, restore the missing evidence and rerun. Never substitute 1 for an unknown intercept or scale.

## Apply supplied factors

Save the two tab-separated blocks as `models.tsv` and `tests.tsv`. All examples use synthetic measurements.

```tsv
ANALYSIS	POLICY	INTERCEPT	REFERENCE_VARIANTS	BLOCKS	TWO_STEP	SCALE
first	inflate-only	0.97	NA	NA	NA	1
second	as-estimated	1.21	NA	NA	NA	1
check	report-only	1.21	NA	NA	NA	1
unknown	as-estimated	NA	NA	NA	NA	1
```

```tsv
ANALYSIS	MARKER	BETA	SE	CHI2	EA
first	m1	-0.4	0.2	NA	A
second	m1	-0.4	0.2	NA	A
check	m2	NA	NA	4	T
unknown	m3	1	0.1	NA	C
```

```sh
java -jar omicsmatic.jar ldsc-tools calibrate --models models.tsv --input tests.tsv --out adjusted
```

The first standard error stays at 0.2. The second becomes 0.22. The check retains χ² = 4. The last target has `MISSING_INTERCEPT`. Separate models can reuse a target name. The program streams all targets in input order, including repeated records. Resolve duplicates before meta-analysis.

## Fit a panel and test an effect multiplier

Save the next three blocks as `fit.tsv`, `panel.tsv` and `effects.tsv`. The small exact example illustrates the arithmetic. Real fits need an appropriate genome-wide population and block design.

```tsv
ANALYSIS	POLICY	INTERCEPT	REFERENCE_VARIANTS	BLOCKS	TWO_STEP	SCALE
demo	as-estimated	fit	2000000	3	NA	paired
```

```tsv
ANALYSIS	MARKER	CHI2	LD	WEIGHT_LD	N	RESIDUAL_BETA	REFERENCE_BETA
demo	v1	1.1875	2	1	400000	-0.75	-0.9375
demo	v2	1.21875	3	1	400000	-0.625	-0.78125
demo	v3	1.25	4	1	400000	-0.5	-0.625
demo	v4	1.28125	5	1	400000	-0.375	-0.46875
demo	v5	1.1875	2	1	400000	-0.25	-0.3125
demo	v6	1.21875	3	1	400000	-0.125	-0.15625
demo	v7	1.25	4	1	400000	0	0
demo	v8	1.28125	5	1	400000	0.125	0.15625
demo	v9	1.1875	2	1	400000	0.25	0.3125
demo	v10	1.21875	3	1	400000	0.375	0.46875
demo	v11	1.25	4	1	400000	0.5	0.625
demo	v12	1.28125	5	1	400000	0.625	0.78125
```

```tsv
ANALYSIS	MARKER	BETA	SE	CHI2
demo	target	-2	0.5	NA
```

```sh
java -jar omicsmatic.jar ldsc-tools calibrate --models fit.tsv --panel panel.tsv --input effects.tsv --out fitted
```

Expect an intercept of 1.125, observed-scale SNP heritability of 0.15625, multiplier of 1.25, adjusted effect of −2.5 and adjusted χ² of 16/1.125. Treat the multiplier as a sensitivity analysis unless the author protocol specifies this estimator.

## Input contract and interpretation

Use UTF-8 TSV or gzip, exact headers in the order above and unquoted fields. Use `NA`, `.` or `-` for unavailable measurements. Use plain identifiers without whitespace. Extra columns after target `CHI2` carry through by name and must avoid reserved output names. The program does no allele matching, QC, imputation or LD score estimation.

- Choose `as-estimated` to use the positive intercept as supplied or fitted. Below one this increases χ². Choose `inflate-only` to floor the factor at one. Choose `report-only` for a diagnostic fit with unchanged target statistics and `SCALE=1`. Use a single explicit policy for each model.
- For `INTERCEPT=fit`, supply a reference variant count M, a block count and a prepared panel in contiguous groups in genome order. Each model needs unique markers, nonnegative χ², LD scores, weight LD scores and positive sample sizes. Use `NA` for a free fit or a positive `TWO_STEP` cutoff for the first stage. All rows contribute to the final slope. Use the same regression settings and reference population as the original analysis. The existing [Java implementation](../../src/main/java/org/jlinalg/xwas/LdscHeritability.java) accepts up to two million rows per fit. The target stream is separate.
- Supply `SCALE=1` to keep the original units, or a verified positive multiplier. With `paired`, provide aligned effect pairs on **every** panel row, including strong markers outside the first-stage fit. The sensitivity estimate is the through-origin slope Σxy/Σx², with residual effect x and reference effect y. Use matching people, phenotype and allele conventions. For any other scale leave both panel effect columns missing.
- Supply either β and positive SE or a nonnegative one-degree-of-freedom χ². A χ²-only test requires unit scaling. Given applied factor c and multiplier s, the adjusted effect is sβ, adjusted SE is s × SE × √c and adjusted χ² is raw χ²/c. The multiplier changes units, leaving the test unchanged for fixed c. Calculations condition on the chosen factors and omit their uncertainty.
- Inspect `models.tsv` for the original and applied factors, scale source, fit statistics, row counts and skipped targets. `adjusted.tsv` includes raw and adjusted values, two-sided P and −log₁₀ P. Use the log column when the probability rounds to zero. Check `manifest.yaml` for input digests. The single-factor `intercept-adjust` command remains available.

## Which part of each paper does this cover?

| Study | Choice to check before using results |
| --- | --- |
| [P074](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/) | The study inflated SE only when the intercept exceeded one, before GWAMA. Select `inflate-only`. The original used LD score v1.0.1. Check the software version separately for a new fit. |
| [P120](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/) | Methods single out FinnGen hypothyroidism (1.21), CHB-CID/DBDS TSH (1.19) and UK Biobank TSH (1.1). [Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695664.1/41588_2025_2410_MOESM4_ESM.xlsx) shows 1.11 at ST1 D10 for UK Biobank TSH. Confirm the intended precision before replication. Use the intercept in column D. Column C is λGC. Avoid automatically correcting the other rows. |
| [R001](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387189/) | The recessive age-at-menopause intercepts were 0.97 in Iceland, 1.01 in the UK and Denmark and 1.02 in Norway. Verify how to handle Iceland before combining results. |
| [R033](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/) | Match each diabetes GWAS to the appropriate ancestry-specific reference. [Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx) gives intercepts in ST3 column V and genomic control factors in U. Do not use one pooled factor for all studies. |
| [R035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12119359/) | The authors adjusted burden χ² for relatedness and stratification using a 1.1-million-variant panel. Supply the corresponding factor and one-degree-of-freedom statistics. Their separate genetic-correlation analysis is outside this command. |
| [R047](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/) | The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describes rescaling effects from leave-one-chromosome-out residuals using the same 1.1 million variants. It gives no exact formula. Obtain the original factors for replication. The command accepts prepared effects and does not fit BOLT-LMM. |

## Reproduce the checks

From the checkout, use Java 17 or later and Python 3.11 or later. The optional verifier reads two public supplements into memory and checks source hashes. It needs network access. The Java analysis itself works offline.

```sh
python tools/literature/ldsc_calibrate/check.py --jar omicsmatic.jar --out fresh-check
```

The verifier tests 24 free and 24 two-step fits against [pinned CBIIT/ldsc 3.0.2 controls](../../src/test/resources/org/jlinalg/xwas/ldsc-hsq/PROVENANCE.json). Another 24 fixed intercepts are supplied directly. These cover 5,616 panel rows and 336 targets. The effect pairs are synthetic.

The 15 P120 and 136 R033 table values include 84 below one, four equal to one and 63 above one. Both adjustment policies are exercised on both types of synthetic test for every value, making 604 comparisons. This checks the formulas independently of which studies actually used each correction.

A synthetic panel of 1,100,000 variants has a known intercept and slope. The 1,100 strongest markers have different effect scaling. The verifier checks that the first stage excludes these markers and the final slope and effect calibration include them. It also tests the four R001 values on synthetic statistics. Neither the panel nor the measurements represent participants in the original studies.
