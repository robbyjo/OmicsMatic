# Select variants for GWAS meta-analysis

Use `metal-native` to apply the study rules below to independent, harmonized SNP summaries for one trait and stratum. If the original cohorts are unavailable, audit an existing summary instead. Both modes write a decision for every submitted marker in `eligibility.tsv`. Read **WARNINGS.md** before using **downstream.tsv**.

**Before pooling**, check build, allele alignment, sample overlap and each study's prior filters. Supply one tested, QC-passing row per marker per cohort. Confirm the [METAL file format and genomic control settings](metal-native.md). The profiles cover the selection steps below. They do not reconstruct study-specific imputation, genomic control settings, release differences or phenotype definitions. See [all 29 METAL uses](metal-native-papers.tsv).

## Pool cohorts and select variants

Save the three tables as UTF-8 TSV files. Replace `omicsmatic.jar` with the path to the CLI.

`a.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	A	C	.2	-	1000	.1	.02	+
M2	A	C	.1	-	1000	.1	.01	+
M3	A	C	.2	-	100	.1	.02	+
```

`b.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	C	A	-.3	-	1000	.2	.999	+
M2	C	A	-.2	-	1000	.2	.99	+
M3	C	A	-.1	-	100	.2	.99	+
```

`mac.tsv`

```tsv
MARKER	MAC
M1	42
M2	40
M3	6
```

```sh
java -jar omicsmatic.jar metal-native --scheme stderr --inputs a.tsv b.tsv --qc-profile p130-methods --qc-table mac.tsv --out pooled
```

M1 passes because one cohort exceeds 1%. Both cohorts contribute to its estimate. M2 reaches exactly 1% and is excluded before pooling. With `p130-results` it passes. M3 enters the fit and fails the subsequent minor allele count (MAC) requirement. The selected table contains only M1 under `p130-methods`.

## Audit a published table

Use the exact header below. Supply one unique marker identifier per row, a hyphen or `NA` for unavailable values and positive integers for cohort counts and sample sizes. MAJOR is the number of the three designated studies passing QC (0–3). MAX_MAF is the largest cohort minor allele frequency. MAF and MAC refer to the combined sample. LOG10_HET_P is the base-10 logarithm of the heterogeneity P value, **zero or negative**. Reverse the sign of a reported −log10(P). Preserve the reported precision.

`summary.tsv`

```tsv
MARKER	COHORTS	MAJOR	MAX_MAF	MAF	MAC	N	LOG10_HET_P
A	-	-	-	.02	-	300	-
B	-	-	-	.02	-	299	-
C	-	-	-	.02	-	401	-
```

```sh
java -jar omicsmatic.jar metal-native --qc-profile p162 --qc-summary summary.tsv --total-n 400 --out audit
```

A passes at 75% coverage. B is excluded. C is **skipped** because its association sample size exceeds the stated total. Check the denominator and rerun. This mode returns selected rows from the supplied summary without estimating any associations. Omit all pooling options.

## Choose the rule

Use `--scheme stderr` for inverse-variance pooling. R034 also accepts `samplesize` because the specific weighting choice is unresolved. For `--qc-table`, use the indicated columns in order with exact header case and tabs. Match marker identifiers exactly. Use independent estimates of pooled quantities. A weighted frequency estimated from standard errors cannot recover an allele count.

| Profile and paper | Rule | Additional pooling inputs |
|---|---|---|
| [p130-methods and p130-results](https://www.nature.com/articles/s41588-024-01939-9) | Maximum cohort MAF >0.01 in Methods or ≥0.01 in Results before genomic control and pooling. Retain all contributing cohorts for accepted variants. Require MAC ≥20 after pooling. | FREQ on every input row and a table with `MARKER MAC`. Review the count of exact 1% ties. |
| [p088](https://www.nature.com/articles/s41588-024-01975-5) | Pooled MAF >0.005. | Table with `MARKER MAF`. |
| [p107](https://www.nature.com/articles/s41588-026-02713-9) | Presence after QC in at least two of EADB TOPMed, FinnGen and UKB, with heterogeneity P ≥5×10⁻⁸. | `--major-studies 1,2,3` when those cohorts are the first three files in that order. Indices are one-based. Other studies can contribute to the fit. |
| [p136](https://www.nature.com/articles/s41588-024-01913-5) | Pooled MAF ≥0.001 and heterogeneity P ≥10⁻⁶ where testable. | Table with `MARKER MAF`. Inspect SINGLE_COHORT rows separately. |
| [p162](https://www.nature.com/articles/s41588-026-02704-w) | Pooled MAF >0.01 and association N ≥75% of stratum N. | Table with `MARKER MAF N`. Both modes require `--total-n` for this stratum. |
| [r034](https://www.nature.com/articles/s41586-024-07148-y) | At least seven contributing cohorts. | One metabolite per run. Verify the scheme with the study authors. |

## Interpret results and warnings

- **EXCLUDE_PRE** removes a marker from the entire fit. Only P130 uses this decision. Its screen compares exact input decimals, including frequencies like 0.99.
- **EXCLUDE_POST** records a failed threshold. A known failure takes precedence over missing or inconsistent evidence. Inspect all comma-separated reasons, including N_EXCEEDS_TOTAL.
- **SKIP** means evidence required for a decision was unavailable or inconsistent. Supply the missing values or verify the stratum and rerun. Never cap N or treat an unavailable statistic as zero.
- **INCLUDE** identifies the rows in `downstream.tsv`. For P136, single-cohort rows remain eligible on frequency alone, following the published tables. Their heterogeneity is untestable. The audit accepts a missing value or a printed zero placeholder and records `SINGLE_COHORT` with heterogeneity unavailable.
- In pooling mode, post-fit screening preserves `primary.tsv` and the population used for optional `--post-gc`. Selected estimates come from the primary fit. Match the selected identifiers to `post-gc.tsv` if the analysis requires the second pass. Overlap correction and `--exclude-singletons-from` cannot be combined with these profiles.
- **SKIP3** means a required input file is unavailable. Restore it before retrying. **FAIL2** means check the reported input or calculation error, including duplicate IDs, incompatible alleles, impossible values or unmatched table rows. Read `analysis-status.json` and `WARNINGS.md` and retry in a fresh directory.

## Verify the implementation

Run this from the repository root with Python 3.10 or newer, Java and internet access. The [verifier](../../tools/literature/metal_native/check_eligibility.py) hashes [three public supplements](../../tools/literature/metal_native/check_thresholds.py) in memory. It checks 800 simulated markers across eight runs, compares the existing calculations to captured METAL results and audits eight worksheet ranges. Read `comparison.json` for the checksums and historical rounding differences.

```sh
python -B tools/literature/metal_native/check_eligibility.py --jar omicsmatic.jar --out checks
```

The workbook controls count table rows. Tables overlap and can contain multiple associations per variant. P136 ST4 and ST5 contain 7,796 rows including 145 single-cohort entries. R034 Tables S4 and S5 contain 9,071 rows, ten exactly at seven cohorts. For P162 ST3, ST5, ST7 and ST8, the article totals used are 1,092,828, 815,910, 594,184 and 498,123 respectively. Of 422 rows, 44 exceed the first two totals and require review. ST7 row 91 has N = 445,473 against a minimum of 445,638. These discrepancies depend on the chosen denominators and published precision. Confirm the authors' actual filtering inputs before drawing conclusions. This is a check of published fields and rule behavior. Full cohort reproduction remains open.
