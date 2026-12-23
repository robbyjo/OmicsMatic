# Compare recurrent genes across two cohorts

**Use the workbook results for a Table 1 audit only.** [Figure 1c](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41588-024-01929-x/MediaObjects/41588_2024_1929_Fig1_HTML.png) labels 762 comparators. The [R006 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) describe 762 BeatAML samples, 531 at initial diagnosis and 323 selected patients. [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) specifies 323. Obtain the authors’ figure-specific counts and denominator before trying to reproduce the panel.

## Compare your own cohorts

Use Java 17 or later. Prepare the three tab-separated inputs described in [patient recurrence](aml-recurrence.md). Include every assessed patient, including those without events. Verify that cohorts are independent and all included genes were assessed in both groups. Absence of a qualifying event counts as zero. Use a new output directory each time.

```sh
java -jar omicsmatic.jar clone-tracking recurrence-compare --source cohorts --input events.tsv --subjects subjects.tsv --genes genes.tsv --out comparison --no-config --no-log
```

1. Review gene exclusions and protein-altering annotations. The minimum variant allele fraction is 0.02, inclusive. Multiple qualifying calls for the same patient and gene contribute one carrier.
2. Select genes with at least two recurrence-eligible discovery patients and a discovery frequency of at least 4%. Frequency-only individuals contribute to both numerator and denominator for frequency calculation. Comparison cohort calls never select a gene.
3. Check `review.tsv`, `summary.tsv` and `genes.tsv` before interpreting `contrasts.tsv`. For each tested gene the rows of the two-by-two table are discovery and comparison. Columns count carriers and noncarriers. The effect is the discovery percentage minus the comparison percentage, in percentage points.

The native Java test sums conditional hypergeometric probabilities at most as large as the observed probability, using a relative tolerance of 1e-7 for ties. These are **unadjusted**, two-sided Fisher tests after discovery selection. They are exploratory. Differences in ascertainment, coverage and other cohort characteristics can affect results. Do not use these tests to establish causality or guide treatment.

## Audit the public workbook

Download the linked supplementary workbook unchanged as `R006.xlsx`. Its SHA-256 is `5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06`. This mode accepts the original workbook only.

```sh
java -jar omicsmatic.jar clone-tracking recurrence-compare --source r006 --input R006.xlsx --out study --no-config --no-log
```

Check the source fractions in `frequencies.tsv`. Only a unique integer count at the displayed precision is eligible. Of 162 recurrent genes, 33 meet the discovery threshold. **FLT3 has no compatible count.** No integer divided by 323 rounds to 25.00%. Its comparison count, effect and P value remain `NA`. Request the unrounded count and denominator before testing it.

Of the 32 remaining genes, 14 have nominal P below 0.05. The figure displays 27 pairs. The table below compares the eight annotated P values with an independent calculation from Table 1. Only PHIP agrees at the displayed precision. Its compatible counts are 7/100 and 1/323, a difference of +6.69 percentage points.

| Gene | Figure 1c label | Table 1 two-sided P |
|---|---:|---:|
| PHIP | <0.001 | 0.000225 |
| ASXL2 | <0.001 | 0.012175 |
| INFL3 (assumed IFNL3) | 0.005 | 0.012175 |
| MN1 | 0.005 | 0.002982 |
| MYC | 0.003 | 0.029881 |
| SRSF2 | 0.01 | 0.067265 |
| TUBB8B | 0.005 | 0.002982 |
| WNK2 | <0.001 | 0.012175 |

**Confirm the gene label.** Figure 1c prints INFL3. Table 1, Figure 1a and Figure 1d give IFNL3. The comparison pairs them provisionally. The [frequency audit](frequency-audit.md) keeps both labels and tests all possible comparator counts at 323, 531 and 762. None of the three denominators reconciles the full figure with Table 1.

### Check reported clonal hematopoiesis

Table 7 rows 10 and 12 repeat a TET2 event. The tally compares sample, gene and MANE HGVS, rejects conflicting fractions and counts the duplicate once. It uses Table 5 only for roster membership. See [copy-number burden](cna-burden.md) for risk-group discrepancies.

- `ch-summary.tsv` reports 17 rows, 16 distinct events, nine genes and 11 of 100 patients listed.
- `ch-counts.tsv` gives 89 patients with zero listed events, eight with one, one with two and two with three. Zero means unlisted.
- `ch-genes.tsv` counts distinct patients per gene. No patient identifiers are exported. The Percent field is checked as a fraction. The underlying cell-specific measurements needed to reassess the published classifications are unavailable here.

## Interpret warnings and repeat the checks

Read `WARNINGS.md` and `analysis-status.json`. On `SKIP3`, restore missing inputs or supply the comparison cohort. On `FAIL2`, correct invalid rows or conflicting options, or restore the pinned workbook. Retry in a fresh directory. For `NO_RESULT`, review eligibility and coverage. `NOT_RECURRENT`, `BELOW_4_PERCENT` and `INCOMPATIBLE` rows have no test. The original Churchill run remains skipped.

The authors list SAS 9.4, R 4 and TIBCO Spotfire S+ 8.2 together. Individual tests cannot be assigned to a specific package. See [other R006 statistical comparisons](aml-statistics.md). The [verification results](aml-comparison/RESULTS.json) cover the workbook, a simulated two-cohort example, failure handling, independent integer probability sums and [R fisher.test](../../tools/literature/aml_comparison/reference.R). Java analysis runs without R. To repeat the independent checks from the repository root, use Python 3 and an installed Rscript.

```sh
python tools/literature/aml_comparison/verify.py --jar omicsmatic.jar --workbook R006.xlsx --out verification
```
