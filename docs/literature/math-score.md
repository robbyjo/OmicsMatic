# Score mutant allele tumour heterogeneity in Java

Use `p042-somatic-qc math` with prepared human tumour variant allele fractions (VAFs) or a table of existing MATH scores. **Confirm sample identity, locus selection and cohort before interpreting a group.** The [breast cancer study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) and its [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx) give conflicting group sizes for the 45 patients receiving first-line HER2-targeted therapy.

| Source | High (≥40) | Low (<40) |
| --- | ---: | ---: |
| Figure 5a caption | 18 | 27 |
| Supplementary Tables 1 and 7 column headings | 22 | 23 |
| Supplementary Table 7 initial stage counts, summed by printed column | 23 | 22 |

Table 12 identifies 45 eligible participants among 1,364. It does not give individual MATH scores. Obtain the authors' selected loci, full-precision scores and assignments before attempting the clinical comparison. Do not swap groups or assign patients from totals. CancerVision execution, clinical interpretation and survival analyses remain outside this command.

[Compare germline genotype counts and ranked signature groups](genotype-comparison.md) for P042. Report carrier and allele frequencies separately.

## Score prepared loci

Use Java 17 or later with the JAR from this revision. In these examples replace `omicsmatic.jar` with its path. Use UTF-8, literal tabs and a new output directory. Keep inputs and outputs private. Use opaque identifiers without whitespace. Each series is an independent caller or set of reviewed observations. A sample may occur in multiple series. Within a sample and series, supply one measurement per distinct locus identifier.

Save this example as `prepared.tsv`.

```tsv
sample	series	locus	tumor_vaf
A	reviewed	L1	0.10826
A	reviewed	L2	0.14826
A	reviewed	L3	0.18826
B	reviewed	L1	0.12
B	reviewed	L2	0.14
B	reviewed	L3	0.16
C	reviewed	L1	-
C	reviewed	L2	0.14
```

```text
java -jar omicsmatic.jar p042-somatic-qc math --input prepared.tsv --out measured --no-config --no-log
```

The [Mroz and Rocco method](https://pmc.ncbi.nlm.nih.gov/articles/PMC3570658/) uses the median VAF and the median of absolute deviations from that median. Multiply the deviation by 1.4826, then divide by the median VAF and multiply by 100. The [published method](https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1001786) explains the scaling. The score can exceed 100. The unrounded ratio determines the group by exact decimal comparison before division. Output ratios use up to 34 significant digits. Extremely close scores can display the cutoff even when the underlying ratio lies below it.

- Sample A scores exactly 40 and is HIGH. Sample B is LOW. C has a missing value and stays UNRESOLVED. See the counts in `summary.tsv`. The equality count is included in HIGH.
- Use fractions from zero through one. A zero is measured. A dash means unavailable. No row is silently filtered. For this implementation, a missing measurement, fewer than two loci, or a zero median withholds that sample's score. A single locus cannot support a dispersion comparison. Review `status` in `scores.tsv`.
- Check [caller evidence](caller-comparison.md) separately. The reported P042 upper VAF threshold is unusual. This method does not apply that limit, an implicit lower cutoff, a purity adjustment or a caller merge. Document the upstream selection. There is no automatic transition from a caller decision to a MATH input.
- Use decimal values of at most 128 characters with decimal scale from −128 through 128. Reject percentages, duplicated IDs, malformed values and extra columns.

## Group supplied scores

Save as `existing.tsv`. Keep the source precision. Each sample and series must occur only once. Use values between zero and 148.26, the theoretical maximum for the scaled ratio on nonnegative observations. A dash leaves the group unresolved.

```tsv
sample	series	math
A	published	39.9999
B	published	40
C	published	-
```

```text
java -jar omicsmatic.jar p042-somatic-qc math --scores existing.tsv --cutoff 40 --out grouped --no-config --no-log
```

A is LOW, B is HIGH and C stays unresolved. The default cutoff of 40 follows the CUBRICS cohort. Other cohorts require a justified threshold. For example, P042 used upper and lower quartiles in METABRIC. This two-group command cannot identify those quartile groups. Keep the middle half separate when following that analysis.

**Read WARNINGS.md and analysis-status.json before using results.** SKIP3 indicates a missing input. Restore it first. For FAIL2, correct the input format or options. Both require a new output directory. NO_RESULT means no sample could be scored. A zero process exit alone does not guarantee an estimate.

## Independent checks

The [aggregate results](math-score/RESULTS.json) cover an independent human colorectal cancer example and a separate audit of the P042 paper. No patient-level data are included here.

1. The [MesKit data validation](https://github.com/bioc/MesKit/blob/508bb658848a0853e694e25ca20cdaca722b6d25/R/validation.R) removes zero VAFs. The replay explicitly selects 14,279 of 38,337 rows. All eight published values in [section 6.1.1](https://bioc.r-universe.dev/MesKit/doc/MesKit.html) agree to three decimal places. These samples check the arithmetic only.
2. Keeping all rows instead leaves 44 of 57 samples with zero median. Across both selections Java and base R agree on 70 scores, 44 withheld estimates and 412 numeric fields. The maximum absolute difference was about 5 × 10⁻¹³.
3. The [fixed-margin Fisher tests](fisher-tables.md) agree with base R for seven tables using the printed counts, including Unknown. All six Supplementary Table 7 categorical P values agree to three decimals. That agreement cannot establish the column labels because exchanging columns preserves a two-sided Fisher probability.
4. Supplementary Table 1 reports 0.762 for initial stage. The stated two-sided exact test yields 0.843. An uncorrected Pearson test gives 0.762, with 12 of 14 active cells having expected counts below five. This sparse-table comparison cannot establish the authors' test choice. Confirm the method and original counts with the authors.

To rerun, place the [study workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx) in a private folder called `sources` as `P042.xlsx`. Save the [MesKit example](https://raw.githubusercontent.com/bioc/MesKit/508bb658848a0853e694e25ca20cdaca722b6d25/inst/extdata/CRC_HZ.maf) alongside it as `CRC_HZ.maf`. Run from the repository root with Python 3.10+, base R and Java. The [verifier](../../tools/literature/math_score/verify.py) checks both file hashes. Use a fresh private folder for verification and discard intermediate tables after review.

```text
python tools/literature/math_score/verify.py --source sources --jar omicsmatic.jar --out verification
```
