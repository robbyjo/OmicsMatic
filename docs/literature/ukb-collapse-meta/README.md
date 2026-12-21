# Cross-ancestry collapsing tests for aggregate data

[Assign R047 rare-variant carriers](../ukb-carriers.md) for 31 coding and untranslated-region models. Generate ancestry-specific counts or adjusted effects for pooling. Verify the Table S22 caution list separately.

[Carss et al., R047](https://www.nature.com/articles/s41586-025-09272-9) combined results from up to five genetic ancestry groups. The binary and quantitative commands start with carrier counts or fitted regression coefficients. These aggregate modes do not assign carriers, filter variants, fit the cohort regressions, apply the authors’ gene caution list or select significant associations. The [supplementary methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describe the pooling step under “Multi-ancestry meta-analysis of region-based PheWAS”. The input for `ukb-loci` is a separate single-cohort GWAS table.

**Check WARNINGS.md and analysis-status.json first.** For **SKIP3**, restore a readable input and retry in a new output directory. For **FAIL2**, correct the indicated option, line, group, scale or file permissions. Neither exit code yields a usable association table. Invalid options or an existing destination can fail before a report is created. A valid run with no informative contrasts reports **NO_RESULT** and exits zero. Inspect the status of each row even when the overall run completed.

## Prepare the inputs

Use one unquoted tab-delimited UTF-8 file per mode. A `.gz` suffix selects gzip. The examples below contain literal tabs and synthetic counts. Use text identifiers without quotes or outer whitespace. Sort in ascending Java string order by trait, gene and mask. Include sequencing technology and analysis model in the mask whenever they differ. Keep independent samples and the same case definition, allele direction, phenotype scale and covariate model across ancestry groups. Never combine WES and WGS measurements of the same people as independent groups.

Start a file named `carriers.tsv` with this layout.

```tsv
trait	gene	mask	ancestry	case_carriers	case_noncarriers	control_carriers	control_noncarriers
T1	G1	WGS_dominant	A	12	5	7	10
T1	G1	WGS_dominant	B	8	9	4	13
T1	G1	WGS_dominant	C	1	3	4	18
```

For quantitative traits use fitted carrier-minus-noncarrier effects and positive standard errors in `effects.tsv`. Do not enter odds ratios or p-values. R047 used transformed quantitative traits with covariate adjustment. There is no binary case cutoff in this mode.

```tsv
trait	gene	mask	ancestry	beta	se
T2	G1	WGS_dominant	A	0.3	0.1
T2	G1	WGS_dominant	B	0.1	0.2
```

```sh
java -jar omicsmatic-0.4.1.jar ukb-collapse-meta binary --input carriers.tsv --out carrier-results --no-config --no-log
java -jar omicsmatic-0.4.1.jar ukb-collapse-meta quantitative --input effects.tsv --out effect-results --no-config --no-log
```

The first example retains A and B. C has only four cases in total. The second example gives a pooled coefficient of 0.26. Each contrast admits up to five unique ancestry identifiers, checked without regard to case. Missing groups cannot be inferred. Supply all available eligible strata and review the number in the output. Duplicate strata, malformed fields, invalid standard errors, unsorted groups and numeric range errors invalidate the file. A failed late row discards the earlier pooled rows.

## Read the output

- `decisions.tsv` records the source line and inclusion decision for each submitted stratum. The five-case threshold applies to all cases, including noncarriers. This implementation excludes a stratum without controls. A constant carrier margin contributes no information to conditional inference. The output reports both eligible and informative counts. A group without information retains its key with `NO_RESULT`.
- `pooled.tsv` contains the estimate, 95% limits and two-sided p-value. `NA` denotes an unavailable field. Odds ratios above one mean carriage is more common among cases. `BOUNDARY` flags zero or infinite odds. For a single eligible table, `FISHER` combines a two-sided Fisher test with the cross-product odds ratio, log-scale SE and a Woolf interval using 1.96 when all four counts are positive.
- For multiple eligible tables, `EXACT_CMH` conditions on the separate margins. The code convolves the individual hypergeometric supports in log space. The two-sided p-value sums null masses no larger than the observed mass times 1.0000001. The odds ratio solves the conditional mean equation and the interval inverts inclusive one-sided tails at 0.025. The method is an implementation choice supported by the tests below. R047 names CMH without documenting the exact argument or software release.
- `estimate`, `lower` and `upper` use [R’s exact-test convention](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/mantelhaen.test.html) with an absolute root tolerance of about 0.000122 on odds or reciprocal odds. The compatibility fit convolves ordinary-scale probabilities before tilting, reproducing how small tail masses round. Compare `refined_or`, `refined_lower` and `refined_upper`, which solve on log odds with a tighter tolerance. `CHECK_PRECISION` flags a difference over 1% relative to the refined value on any of the three quantities. When ordinary tail masses vanish near the observed count, `REFINED_ONLY` flags use of the log-space fit in both sets of columns. Otherwise boundary status takes precedence. Keep the calculation convention with reported results.
- `asymptotic_statistic`, `asymptotic_p` and `asymptotic_or` give the approximate CMH test and Mantel–Haenszel common odds ratio. `corrected_statistic` and `corrected_p` show the continuity correction. Sparse tables can give very different results. `log10_p` is the signed base-10 logarithm of the primary probability. The conditional CMH calculation retains it even when the probability underflows.
- `WALD` reports one quantitative effect. `IVW` weights two to five estimates by inverse squared SE and reports a fixed-effect normal z test, Cochran’s Q, its p-value with K−1 degrees of freedom and I² as a fraction. No adjustment for multiple testing is applied.
- `manifest.yaml` records the mode, input and output hashes, counts and command options. The Java run only needs the packaged JAR. The verifier scripts below additionally need Python 3.11 or later with network access for the public tables, or base R for the synthetic tests.

For predictable memory use the CLI processes one sorted group at a time. It limits each binary stratum to 2,147,483,647 observations, single-table Fisher inference to one million support points and exact stratified inference to 100,000 support points and 25 million convolution terms per contrast. A limit error requires checking the data or using an appropriate large-support test. Splitting a contrast changes the hypothesis.

## Checks and limits

The [study comparison](../../../tools/literature/ukb-collapse-meta/verify_study.py) checks [R047 Table 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM7_ESM.xlsx) and [Table 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM8_ESM.xlsx). Twelve single-ancestry binary results reproduce the published output at the displayed precision. For 55 quantitative rows, the printed coefficient and SE serve as single-effect inputs. This tests the identity and normal approximation only. Using the printed inputs gives a maximum relative p-value difference of 38.1% and a maximum absolute difference of 1.65 × 10⁻⁷. The underlying coefficients and per-ancestry inputs for pooled R047 rows remain unavailable. No participant data were used.

[Wang et al.](https://www.nature.com/articles/s41586-021-03855-y), reference 11 in the R047 methods, supply separate carrier tables in [Supplementary Table 16](https://pmc-oa-opendata.s3.amazonaws.com/PMC8458098.1/41586_2021_3855_MOESM3_ESM.zip). This older paper is a method check outside the 250-paper cohort. The [binary verifier](../../../tools/literature/ukb-collapse-meta/verify_wang.py) checks the first 100 eligible rows and the midpoints of 100 bins covering the remaining eligible rows. Of 60,064 records, ten failed the stratum criteria and two exceeded the work limit. Selection occurs before reading Java results. The primary comparison keeps the published stratum order. Preserve that order when reproducing results. An additional run alphabetizes strata to expose rounding sensitivity. For LDLR in row 76 this changed the conventional odds ratio by 0.00000057. The panel includes 36 two-group, 75 three-group and 89 four-group tests. All 200 p-values, odds ratios and confidence limits agree within 10⁻⁷ relative error, including matching zero and infinite boundaries. For 33 rows, the refined calculation differs by more than 1% on at least one estimate or limit. The largest discrepancy is about 42% on an upper limit. Preserve both sets of values when examining these cases.

For example, HBB in Excel row 2 has an exact p-value of 3.481425713 × 10⁻¹¹⁸. Both approximate CMH probabilities underflow. The ordinary-scale conditional odds ratio is 1,186.28 and the more precise log-space estimate is 1,223.59. This illustrates why an asymptotic result cannot stand in for the source calculation. The older paper’s quantitative table uses a different model and is excluded from the IVW check.

[Independent R checks](../../../tools/literature/ukb-collapse-meta/verify_pooling.R) use 88 binary and 84 quantitative groups with two to five strata. The 1,548 numerical comparisons include exact and approximate CMH results, a fixed-effect reference calculation and heterogeneity measures. They test the statistics independently of study replication. The Python scripts pin the public input checksums and report differences in their output folders.

Run the following from the repository root with a local package. Use a new destination each time.

```sh
Rscript --vanilla tools/literature/ukb-collapse-meta/verify_pooling.R java build/cli/omicsmatic-0.4.1.jar check-r
python tools/literature/ukb-collapse-meta/verify_study.py --java java --jar build/cli/omicsmatic-0.4.1.jar --out check-r047
python tools/literature/ukb-collapse-meta/verify_wang.py --java java --jar build/cli/omicsmatic-0.4.1.jar --out check-wang
```
