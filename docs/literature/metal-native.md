# METAL summary-statistic meta-analysis in Java

`metal-native` combines **independent cohorts** for one trait and hypothesis at a time. It accepts the same nine-column study files used in the [original METAL workflow](../vignettes/metal-captured-workflow.md). It needs only the OmicsMatic JAR. No original executable, Linux host or installation is required.

**Stop if the cohorts overlap.** This command assumes independent estimates. Use the original overlap workflow with the required settings for analyses such as [P077](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/). Do not pool a discovery study with another table that already contains it. The command checks for repeated file paths, but it cannot detect shared participants.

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
- For variants provide two distinct single-base alleles and `+` or `-` in STRAND. Supply effect-allele frequency in [0,1] for every row or use `-` throughout. Check palindromic markers against a trusted allele map.
- For gene-level results use `-` in both allele columns and FREQ, and `+` for STRAND. Keep genes and allelic variants in separate runs.
- An unused column still needs its hyphen. The command rejects nonfinite numbers, impossible weights, missing fields, duplicate markers and incompatible alleles. A rounded P of zero needs the original probability.
- Input order determines the columns of Direction. Each marker appears once in first-seen order. Compare tables by key. The original program's hash-table output order is different.

## Genomic control

Both stages default to `off`. Confirm the authors' settings and any prior corrections before using either. Do not estimate inflation on a handful of hits or a locus selected for association. Apply the following examples to representative genome-wide summaries only.

```sh
java -jar omicsmatic.jar metal-native --scheme stderr --inputs s1.tsv.gz s2.tsv.gz --gc auto --post-gc auto --out two-pass
java -jar omicsmatic.jar metal-native --scheme samplesize --inputs signed1.tsv signed2.tsv --gc 1.2,1.1 --out weighted
```

`--gc` takes one setting for every study or a comma-separated list in input order. Each setting can be `off`, `auto` or a positive inflation factor. `--post-gc` takes one setting. The automatic estimate uses the upper middle sorted Z² divided by 0.4549364. Applied factors have a minimum of one. Check both the raw and applied values in `control.tsv`.

For STDERR, divide inverse-variance weights by the input inflation factors. For SAMPLESIZE, divide each Z by the square root of its factor and retain the sample weights. The second pass processes the pooled result as one study. Its inputs use METAL's printed precision, including 12 decimal places for effects and standard errors, two for sample weights, four for frequencies and the printed two-sided P for signed Z. A standard error or weight rounded to zero invalidates the second pass.

## Read the result

- **primary.tsv** contains the union of markers and original study directions after alignment. A question mark denotes absence. Use this table for Cochran Q, degrees of freedom, I², heterogeneity P and frequency ranges. `FreqSE` is the weighted population standard deviation of the frequencies. `DeclaredN` sums the supplied N values.
- **post-gc.tsv** appears only when requested. Read the adjusted estimates here and retain the primary table for heterogeneity. Unavailable values are `NA`.
- **log10P** and **log10HetP** are base-10 logs of probabilities, so they are zero or negative. METAL takes heterogeneity P as one for a singleton or Q below 10⁻⁷. For larger Q, `log10HetP` uses the library's log survival function. The extra `metalLog10HetP` uses the historical incomplete-gamma tolerance for comparison. If the historical computation underflows or fails to converge, the command writes `NA` there and warns you.

## Study evidence and limits

The [30-paper cross-reference](metal-native-papers.tsv) identifies the reported use, operation to check and limitations for each study. The first-pass classification includes 18 inverse-variance and two sample-size analyses, plus separate frequency, genomic-control and overlap roles. Seven need the weighting scheme confirmed. Each label counts once in the main catalog. METAL retains its upstream adapter classification and also has this Java implementation.

[Study P200](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) describes correction on both sides of the pooled analysis and a Q test. [P162](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447099/) motivates I², [P140](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) uses sample-size weighting and [P212](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) uses pooled allele frequencies. The original cohorts and settings are required to reproduce those studies. Historical 2011 editions, original overlap estimation, raw genotypes and paper-specific preprocessing remain outside this Java comparison.

For the cross-reference, paragraph numbers are one-based within article body XML paragraph elements or, for [R047](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), Word document XML paragraphs. Source hashes cover the exact downloaded bytes. Paragraph hashes cover concatenated text with whitespace collapsed to single spaces, encoded as UTF-8. The article anchors identify mentions of METAL. Read the surrounding methods for context.

## Verification

The [archived qualification](metal-workflow-development/README.md) contains outputs of the 2020-05-05 source build. The [METAL pooling rules](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/metal/Main.cpp), [gamma calculation](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/libsrc/MathStats.cpp) and [stopping tolerance](https://github.com/statgen/METAL/blob/e2253cc3901df8403a331bd725d4d9fe1edfb19f/libsrc/MathConstant.h) describe the reference behavior.

Run from the repository root with Python 3.11 or later. The verifier uses the committed archive and writes a new report.

```sh
python3 -B tools/literature/metal_native/check.py --java /path/to/java --jar omicsmatic.jar --report comparison.json
```

The 13 independent-cohort captures include two repeated public examples. Comparisons cover 4,033 primary rows and 12 second-pass rows. The historical tail calculation matches all 4,033 printed heterogeneity results. **One full-precision value rounds differently.** For G845 in the automatic SAMPLESIZE case, the library and independent error-function calculation give −0.5471500035, displayed as −0.5472. The historical tolerance gives −0.5471499993, displayed as −0.5471. The report preserves this difference.

Two additional checks use 2,000 printed primary rows each to test automatic post-control with and without prior correction. These are independent calculations from the original primary results. They are separate from the 12 original second-pass rows.
