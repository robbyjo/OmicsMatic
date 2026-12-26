# METAL summary-statistic meta-analysis in Java

[Pool signed Z scores and keep normalized forward alleles](metal-inputs.md) with `--statistic z` and `--alleles forward`. See the P077 indel checks and the unresolved P199 weights.

[Pool deletion and duplication tests by gene](metal-cnv.md) with `metal-native --cnv p114`. Check the P114 summary files and the two permutation threshold calculations separately.

[Run batch METAL analyses and compare cohort exclusions](metal-sensitivity.md) with `metal-native --cohorts`. Use `--exclusions` to omit named cohorts or `--leave-one-out true` to assess each cohort in turn. Check the input roster for shared participants before interpreting changes.

[Pool binary SAIGE results across ancestries](metal-saige.md) with `metal-native --saige p191`. Check the phenotype case count, second-allele frequency and excluded rows before interpreting the estimates.

`metal-native` combines independent or overlapping cohort summaries for one trait and hypothesis at a time. It accepts the same nine-column study files used in the [original METAL workflow](../vignettes/metal-captured-workflow.md). It needs only the OmicsMatic JAR. No original executable, Linux host or installation is required.

[Add pooled METAL frequencies to APEX signals](apex/FREQUENCIES.md) for P212. Choose gene-specific or shared markers and check the reported allele before using a frequency.

[Calculate paired effect differences](metal-contrast.md) before pooling for P107. Compare the combined ε43+ε44 stratum with ε33 within each cohort. Keep the dosage regression, direct interaction model and marginal summaries separate.

[Apply paper-specific selection rules](metal-eligibility.md) for six GWAS studies or audit published summary rows with `--qc-summary`. Read `eligibility.tsv` before using the selected results.

**Check whether participants overlap.** Independent pooling is the default. For overlapping cohorts, use the [sample-size overlap options](#account-for-shared-participants) after checking study order, weights and marker coverage. Do not combine a study with a pooled table containing it as if they were independent. Repeated path checks cannot detect shared participants.

**SKIP3** means the required file is missing. Restore the named file. **FAIL2** means validation or computation failed. Fix the reported issue. In either case retry with a new output path and read `WARNINGS.md` and `analysis-status.json` when available. No primary or post-control table is admitted on failure.

## Start with a small check

Save these as two UTF-8 tab-separated files. Input may be gzipped. Use the exact header, a unique marker ID per file, and a literal hyphen in each unused field.

`a.tsv`

```text
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	A	C	.2	-	100	.1	.2	+
M2	C	G	-.1	-	100	.2	.3	+
```

`b.tsv`

```text
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	C	A	-.3	-	200	.2	.6	+
M3	G	T	.1	-	200	.2	.4	+
```

Replace `omicsmatic.jar` with the path to your executable.

```sh
java -jar omicsmatic.jar metal-native --scheme stderr --inputs a.tsv b.tsv --out pooled
```

The effect for M1 in the second study changes sign after allele alignment. The pooled effect is 0.22, the standard error is approximately 0.089443, Q is 0.2 with one degree of freedom, and the pooled effect-allele frequency is 0.24. M2 and M3 each have just one contributing study. Their Q and I² are zero by convention. They provide no evidence about between-study heterogeneity.

## Choose inputs and weights

| Field | `--scheme stderr` | `--scheme samplesize` |
| --- | --- | --- |
| EFFECT | Signed estimate on a common scale | Sign (`+` or `-`) or signed number |
| PVALUE | `-` | Two-sided P in (0,1]. A zero effect requires P = 1 |
| N | Positive declared effective sample size | Positive effective sample size used as the weight |
| STDERR | Positive standard error | `-` |
| Weighting | Inverse variance after input genomic control | Sum of signed Z scores weighted by √N, divided by √ΣN |

- Align marker IDs, genome build, units, study definitions and tested alleles before pooling. Do all study-specific QC and sample exclusions upstream. Different capitalization of the same marker is rejected.
- By default, for variants provide two distinct single-base alleles and `+` or `-` in STRAND. Supply effect-allele frequency in [0,1] for every row or use `-` throughout. Check palindromic markers against a trusted allele map.
- For gene-level results use `-` in both allele columns and FREQ, and `+` for STRAND. Keep genes and allelic variants in separate runs.
- An unused column still needs its hyphen. The command rejects nonfinite numbers, impossible weights, missing fields, duplicate markers and incompatible alleles. A rounded P of zero needs the original probability.
- Input order determines the columns of Direction. Each marker appears once in first-seen order. Compare tables by key. The original program's hash-table output order is different.

## Account for shared participants

[Study P077](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/) describes a four-cohort aortic-stenosis analysis with participant overlap. The authors used METAL 2020-05-05, effective sample sizes, external European allele frequencies for one study and a downstream exclusion of MVP-only variants. The command below illustrates those operations. Its study order and cutoff are examples. The paper does not establish those settings or the exact per-marker inputs.

```sh
java -jar omicsmatic.jar metal-native --scheme samplesize --inputs ukb.tsv finngen.tsv mvp.tsv prior.tsv --overlap on --z-cutoff 1 --frequency-study 4 --frequency-map frequencies.tsv --exclude-singletons-from 3 --out shared
```

1. Specify at least two study files. The overlapping analysis uses signed Z scores with effective sample sizes. You can replace the single N column with two adjacent tab-separated columns, CASES and CONTROLS. Provide positive whole numbers. The command computes 4 × cases × controls / (cases + controls) for each row. P077's 5,038 cases and 412,301 controls in the UK Biobank group yield 19,908.730677 effective samples. Verify the actual contributing counts for each marker before use.
2. If one cohort lacks frequencies, supply a tab-separated map with columns `MARKER ALLELE1 ALLELE2 FREQ STRAND` in that order. `--frequency-study` is a one-based file index. The map fills only missing hyphens in this study after allele alignment. Exact marker IDs are required. Duplicated keys, incompatible alleles and missing matches fail the analysis. For P077, verify the [reported ALFA European release](https://www.ncbi.nlm.nih.gov/snp/docs/gsr/alfa/ALFA_20230706150541/) and the genome build. Omitting both frequency options leaves the usual all-present or all-absent rule in force.
3. Review **overlap.tsv** for each successive study. The command groups shared markers into 1,000-sample intervals using previously corrected N plus incoming N. It fits the conditional bivariate normal correlation to markers with both absolute Z scores strictly below the cutoff (default 1). Input genomic control precedes this step. Negative estimates become zero. Each estimate applies to **all** shared markers in its interval. The order of files matters. The two diagnostic counts are the number of shared markers and the number retained for fitting.
4. **Inspect empty, sparse and boundary fits.** A bin with no retained pairs receives zero correction and a warning. This cannot establish independence. An exact joint zero can place the historical estimate at one. Check duplicated cohorts, missing values encoded as zero and the adequacy of the estimation set. An input set with no shared markers fails. The command cannot infer participant identities or confirm overlap from cohort membership.
5. Keep `primary.tsv` and `post-gc.tsv` intact. `--exclude-singletons-from 3` writes a separate `downstream.tsv` containing primary rows except those present only in the third file. This leaves the fit and second-pass population unchanged. To filter post-control estimates, join on the retained marker IDs.

### Read corrected weights and frequencies

For each incoming weight n and existing weight W, the fitted covariance term is ρ√(Wn). The updated weight adds n plus twice that term. Corrected N adds n minus that term. DeclaredN simply adds n. The weighted Z numerator accumulates √n × Z. Retain primary Q and I². With post-control, the next pass uses the printed corrected N as its weight.

**Frequency warning.** The reference calculation divides frequency moments by the adjusted weight. Both archived study inputs report 0.3000, yet the adjusted frequency rounds to 0.2573. The program preserves this behavior and issues a warning if the corrected value is below the input range. Review original frequencies before using this value as a population frequency.

The [source pooling rules](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/metal/Main.cpp#L1315-L1372) define the successive corrections. The independent Java likelihood uses sufficient statistics and numerical integration over the central normal square. In both archived runs, 947 of 2,000 pairs passed the cutoff. Java estimated 0.16584998155 against the original printed 0.1658499849. The difference of approximately 3.35 × 10⁻⁹ is inside the optimizer tolerance and remains visible in the report. All 4,000 primary and 2,000 post-control rows matched the original printed fields. These runs reuse the same paired statistics with different output settings.

### Recheck P077

Download the original [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807864.1/41588_2025_2397_MOESM4_ESM.xlsx) unchanged. From the repository root, run the two checks below with Python 3.11 or later.

```sh
python3 -B tools/literature/metal_native/check_overlap.py --java /path/to/java --jar omicsmatic.jar --report overlap.json
python3 -B tools/literature/metal_native/check_p077.py --workbook 41588_2025_2397_MOESM4_ESM.xlsx --report p077.json
```

The first check runs the Java command against archived original METAL results. The second independently checks arithmetic for all 92 distinct `as_metal` loci in Supplementary Table 4. It calculates Z from the published effect and standard error and compares Z² and the two-sided normal P with the supplied values. All 92 remain below 5 × 10⁻⁸. The largest absolute change on the log₁₀(P) scale is 0.01709 at rs77028842. Retain both values. Two insertions or deletions (rs10631913 and rs1555565049) are covered by the arithmetic check. The default alignment accepts single bases. The [forward-allele check](metal-inputs.md#evidence-and-limits) retains both indels in Java. The workbook does not supply the four full pre-pooling tables needed to reproduce the historical overlap fit.

## Genomic control

Both stages default to `off`. Confirm the authors' settings and any prior corrections before using either. Do not estimate inflation on a handful of hits or a locus selected for association. Apply the following examples to representative genome-wide summaries only.

```sh
java -jar omicsmatic.jar metal-native --scheme stderr --inputs s1.tsv.gz s2.tsv.gz --gc auto --post-gc auto --out two-pass
java -jar omicsmatic.jar metal-native --scheme samplesize --inputs signed1.tsv signed2.tsv --gc 1.2,1.1 --out weighted
```

`--gc` takes one setting for every study or a comma-separated list in input order. Each setting can be `off`, `auto` or a positive inflation factor. `--post-gc` takes one setting. The automatic estimate uses the upper middle sorted Z² divided by 0.4549364. Applied factors have a minimum of one. Check both the raw and applied values in `control.tsv`.

For STDERR, divide inverse-variance weights by the input inflation factors. For SAMPLESIZE, divide each Z by the square root of its factor and retain the sample weights. The second pass processes the pooled result as one study. Its inputs use METAL's printed precision, including 12 decimal places for effects and standard errors, two for sample weights, four for frequencies and the printed two-sided P for signed Z. A standard error or weight rounded to zero invalidates the second pass.

## Read the result

- **primary.tsv** contains the union of markers and original study directions after alignment. With a P130 profile, the union includes only markers that passed the cohort MAF screen. A question mark denotes absence. Use this table for Cochran Q, degrees of freedom, I², heterogeneity P and frequency ranges. `FreqSE` is the weighted population standard deviation of the frequencies. `DeclaredN` sums the supplied N values.
- **post-gc.tsv** appears only when requested. Read the adjusted estimates here and retain the primary table for heterogeneity. Unavailable values are `NA`.
- **log10P** and **log10HetP** are base-10 logs of probabilities, so they are zero or negative. METAL takes heterogeneity P as one for a singleton or Q below 10⁻⁷. For larger Q, `log10HetP` uses the library's log survival function. The extra `metalLog10HetP` uses the historical incomplete-gamma tolerance for comparison. If the historical computation underflows or fails to converge, the command writes `NA` there and warns you.

## Study evidence and limits

The [METAL cross-reference](metal-native-papers.tsv) identifies the reported use, operation to check and limitations for each study. Filter the catalog_20261223 column to current for the 29 papers in this edition. P076 was first published on 20 December 2023 and remains marked retired for the earlier edition. The current classification includes 18 inverse-variance and two sample-size analyses, plus separate frequency, genomic-control and overlap roles. Six current papers need the weighting scheme confirmed. Each label counts once in the main catalog. METAL retains its upstream adapter classification and also has this Java implementation.

[Study P200](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) describes correction on both sides of the pooled analysis and a Q test. [P162](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447099/) motivates I², [P140](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) uses sample-size weighting and [P212](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) uses pooled allele frequencies. The original cohorts and settings are required to reproduce those studies. Historical 2011 editions, raw genotypes and paper-specific preprocessing remain outside this Java comparison.

For the cross-reference, paragraph numbers are one-based within article body XML paragraph elements or, for [R047](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), Word document XML paragraphs. Source hashes cover the exact downloaded bytes. Paragraph hashes cover concatenated text with whitespace collapsed to single spaces, encoded as UTF-8. The article anchors identify mentions of METAL. Read the surrounding methods for context.

## Verification

The [archived qualification](metal-workflow-development/README.md) contains outputs of the 2020-05-05 source build. The [METAL pooling rules](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/metal/Main.cpp), [gamma calculation](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/libsrc/MathStats.cpp) and [stopping tolerance](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/libsrc/MathConstant.h) describe the reference behavior.

Run from the repository root with Python 3.11 or later. The verifier uses the committed archive and writes a new report.

```sh
python3 -B tools/literature/metal_native/check.py --java /path/to/java --jar omicsmatic.jar --report comparison.json
```

The 13 independent-cohort captures include two repeated public examples. Comparisons cover 4,033 primary rows and 12 second-pass rows. The historical tail calculation matches all 4,033 printed heterogeneity results. **One full-precision value rounds differently.** For G845 in the automatic SAMPLESIZE case, the library and independent error-function calculation give −0.5471500035, displayed as −0.5472. The historical tolerance gives −0.5471499993, displayed as −0.5471. The report preserves this difference.

Two additional checks use 2,000 printed primary rows each to test automatic post-control with and without prior correction. These are independent calculations from the original primary results. They are separate from the 12 original second-pass rows.
