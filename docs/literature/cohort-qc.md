# Review UK Biobank QC summaries by center

**Check the sequencing center first.** Exactly 95% proper pairing passes the deCODE pairing rule and fails the Sanger main-phase rule. A successful command can contain failed samples. Review `WARNINGS.md` and `decisions.tsv` before acting.

The [Nature study, R047](https://doi.org/10.1038/s41586-025-09272-9) gives separate protocols in [Supplementary Note 3, Table S23 and Figure S14](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). These Java commands read existing summaries locally. They do not call a hosted service. The catalog keeps both Seven Bridges services pending. Keep the inputs, outputs and manifests private.

[Import Sanger QC reports](sevenbridges-rheo/sanger.md) directly with `seven-bridges-qc sanger --reports samples.tsv --out NEW`. Check exact read_haps counts near the 0.2% cutoff.

## Choose the applicable rule

| Measurement | deCODE, Figure S14 | Sanger, main phase |
| --- | --- | --- |
| FREEMIX | Review at 1% or above. Fail at 5% or above. | Below 1% passes. From 1% to below 5%, require double error below 0.2%. At 5% or above fail. |
| Adjusted autosomal depth | Review below 26× | No separate depth test here |
| Autosomal fraction at 15× or greater | Fail below 95% | At least 95%. Isolated low coverage is eligible for top-up review. |
| Proper pairing | At least 95% using the read counts in S23 | Above 95% using the main-phase pair counts |
| Minimum length | No test in S14 | Above 100 bp |
| Array discordance | Fail at 2% or above when chip genotypes are available | Phase 3 requires less than 2% after phase 2 passes |

In the deCODE protocol a FAIL overrides REVIEW. Both sets of reasons survive in the output. The prose uses a strict mismatch threshold above 2% while Figure S14 includes equality. The command follows the figure and flags exact ties. The Sanger overview includes exactly 1% FREEMIX in the double-error check, while the later text says above 1%. The command follows the overview.

## Review a deCODE table

Use the following tab-separated header with one row per sample. The example has exactly 26× adjusted coverage and 95% proper pairing, with an adjusted whole-genome yield of 36,000 bases. It passes Figure S14. The reporting-only double error value is missing.

```tsv
sample	auto_mean_coverage	auto_pct_exc_dupe	auto_pct_exc_overlap	auto_pct_exc_adapter	auto_pct_exc_total	auto_pct_15x	genome_mean_coverage	genome_pct_exc_dupe	genome_pct_exc_overlap	genome_pct_exc_adapter	genome_pct_exc_total	genome_territory	nx	double_error_fraction	freemix	reads_properly_paired	reads_mapped	non_ref_genotype_concordance
X	20.8	.1	.05	.05	.36	.95	30	.1	0	0	.25	1000	.3	-	.009	19	20	.99
```

```sh
java -jar omicsmatic.jar seven-bridges-qc decode --input measurements.tsv --out decode --no-config --no-log
```

Use unquoted UTF-8 TSV files and unique sample IDs starting with an ASCII letter, digit or underscore. Subsequent characters can also include period, colon and hyphen. Use the header order shown. Fractions range from 0 to 1. The command accepts nonnegative decimal inputs with up to 128 characters and up to three exponent digits. Counts are unsigned decimal integers. The autosomal and whole-genome exclusion fractions are separate. Supply all three exclusion components even when one is zero.

* Compute adjusted depth as mean coverage × (1 − duplicate − overlap − adapter) / (1 − total excluded). Apply the same expression to whole-genome fields and multiply by genome territory for yield. Total exclusion must cover the three specified components and stay below one. Both territory and mapped reads must be positive.
* Supply [Picard PCT_15X](https://broadinstitute.github.io/picard/picard-metric-definitions.html#WgsMetrics) as a fraction. The program converts it to percent for comparison with Figure S14. Other percentage columns use the same scale. Discordance is 100 × (1 − non-reference genotype concordance).
* Use `-` for absent chip genotypes. The reported discordance becomes −1. **NO_CHIP means identity is unverified even on a PASS.** Seek the chip comparison before accepting identity. An unavailable NX or double error also takes a dash. Neither determines the Figure S14 verdict.
* Supply only the reported `NX` from the corresponding sexcheck output. S23 labels NX ≤ 0.3 Female and NX ≥ 0.7 Male, with intermediate values Undetermined. The separate methods paragraph 2244 uses a heterozygosity ratio with opposite label direction and strict inequalities. The paper does not establish a conversion. Never substitute the ratio from `gvcf-sexcheck`. If the definition is uncertain, leave NX unavailable.

## Import deCODE reports

```tsv
sample	auto_wgs	genome_wgs	stats	selfsm	nx	read_haps	concordance	truth_sample	variant_type
X	auto	genome	counts	mix	.3	-	chip	Y	SNP
```

```sh
java -jar omicsmatic.jar seven-bridges-qc decode --reports reports.tsv --out review --no-config --no-log
```

Report paths resolve relative to the manifest. NX stays a scalar. Verify assignments manually for unlabelled files.

| Field | Required report |
| --- | --- |
| auto_wgs, genome_wgs | Separate [Picard WgsMetrics](https://github.com/broadinstitute/picard/blob/2.20.3/src/main/java/picard/analysis/WgsMetrics.java) tables with one row. Each needs MEAN_COVERAGE and PCT_EXC_DUPE, PCT_EXC_OVERLAP, PCT_EXC_ADAPTER and PCT_EXC_TOTAL. The first also needs PCT_15X, the second GENOME_TERRITORY. A legacy table without the adapter term fails. |
| stats | [samtools stats](https://github.com/samtools/samtools/blob/1.9/test/stat/11.stats.expected) with one SN count each for reads properly paired and reads mapped. The printed percentage can use a different denominator. |
| selfsm | [VerifyBamID selfSM](https://github.com/statgen/verifyBamID/blob/v1.1.3/src/Main.cpp) with one row, RG ALL, #SEQ_ID equal to sample and numeric FREEMIX. UNKNOWN_SM triggers an unbound sample warning. Resolve the sample assignment before interpretation. |
| read_haps | A [read_haps summary](https://github.com/DecodeGenetics/read_haps/tree/v0.3) with SNP_PAIRS, DOUBLE_ERROR_FRACTION and PASS_FAIL, separated by spaces or tabs. A dash omits this report. Zero pairs yield a missing measurement. Inspect the source flag independently. |
| concordance, truth_sample, variant_type | [Picard summary metrics](https://github.com/broadinstitute/picard/blob/2.20.3/src/main/java/picard/vcf/GenotypeConcordance.java) with matching CALL_SAMPLE and TRUTH_SAMPLE. Choose SNP or INDEL explicitly. Table S23 does not select between them. Undefined values for the chosen type fail. Use three dashes together only for absent chip genotypes. |

Check the eight derived fields in `qaqc_metric.tsv`, the reason columns in `decisions.tsv`, aggregate counts in `summary.tsv` and SHA-256 hashes by manifest line and role in `sources.tsv`. Divisions display up to 34 significant digits. Thresholds use the original supplied digits and exact products. Rounding already present in upstream reports cannot be undone.

## Review Sanger main-phase counts

```tsv
sample	freemix	double_error_fraction	coverage_15x	proper_pairs	min_length	nrd
S1	.01	1/501	19/20	19/20	101	-
S2	.01	1/501	19/20	20/21	101	1/50
```

```sh
java -jar omicsmatic.jar seven-bridges-qc --input sanger.tsv --out sanger --no-config --no-log
```

S1 fails phase 2 at exactly 95% proper pairing. S2 proceeds and then fails identity at exactly 2% NRD. Keep FREEMIX decimal. The other four fractions accept decimals or integer counts written as numerator/denominator. Use double errors over informative pairs, covered over eligible autosomal bases, proper over mapped pairs and discordant over informative calls. Confirm the exclusions and sample set for each denominator. A zero denominator has no defined ratio. Supply a dash for missing double error or NRD, and always leave NRD as a dash until phase 2 passes. [Combine eligible chromosome reports](sevenbridges-nrd.md) for a count-based NRD check. After a top-up, recompute all measurements on the merged data.

## Failure handling and validation

**SKIP3** means a required file is unavailable. Restore it and rerun in a new directory. **FAIL2** means the analysis could not finish. Check the named field, sample binding, report scope, headers and units. Use a fresh output directory. Neither status publishes partial measurement tables. A header-only input produces a NO_RESULT warning.

The [comparison record](cohort-qc/RESULTS.json) covers synthetic decisions and public software fixtures. It provides no estimate of study failure rates. The original participant reports, hosted tasks and unpublished deCODE software remain unverified.

Run the [independent verifier](../../tools/literature/cohort_qc/verify.py) with Python 3.10 or newer and network access to the six pinned sources. It parses the decision conditions from the supplement and compares all reported metrics, reason sets and aggregate counts against rational arithmetic. It uses separate controls for unrelated public examples. The new verification directory contains synthetic inputs suitable for the commands above.

```sh
python -B tools/literature/cohort_qc/verify.py --jar omicsmatic.jar --out verification
```
