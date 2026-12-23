# Audit rounded cohort frequencies and Fisher tests

**Keep missing counts unresolved.** A printed percentage can correspond to zero, one or several integer counts. Even a unique count depends on the stated precision and denominator. Use this command to check published tables and find disagreements before comparing cohorts. It does not recover patient assignments.

## Check the R006 workbook

Save the [original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) unchanged as `R006.xlsx`. Run from the repository root with Java 17 or later. Replace `omicsmatic.jar` with your executable JAR and choose a new output directory.

```sh
java -jar omicsmatic.jar clone-tracking recurrence-audit --source r006 --input R006.xlsx --out study --no-config --no-log
```

[Stiff et al.](https://doi.org/10.1038/s41588-024-01929-x) describe 762 samples, including 531 initial diagnosis samples, and a selected cohort of 323 people. Supplementary Table 1 uses 323. [Figure 1c](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41588-024-01929-x/MediaObjects/41588_2024_1929_Fig1_HTML.png) labels 762. The audit holds discovery counts fixed at their Table 1 values out of 100 and checks the other two denominators as arithmetic scenarios. Samples can be correlated. Do not treat these alternatives as independent patient cohorts.

| Comparator denominator | Compatible percentages out of 162 | Jointly compatible P labels out of 8 | Labels impossible even without the percentage constraint |
| ---: | ---: | ---: | --- |
| 323 | 161 | 1 | INFL3, MN1, TUBB8B |
| 531 | 97 | 0 | INFL3, MN1, TUBB8B |
| 762 | 95 | 0 | MYC |

Only PHIP at 323 matches both printed quantities. No common denominator from 1 through 762 accounts for every percentage. The highest agreement is 161 of 162 at both 323 and 646. A tie cannot establish the authors’ denominator.

**Check the gene label.** Panel c prints `INFL3`. Table 1 and panels a and d use `IFNL3`. The audit pairs these spellings provisionally, retains both in `labels.tsv` and issues a warning. Ask the authors to confirm the gene, numerator, denominator and testing procedure. The comparison uses the printed P labels, without estimating frequencies from plotted heights.

**FLT3 remains unresolved.** No count out of 323 gives the displayed 25.00%. The workbook output retains `NA`. Only if 25% was rounded to a whole percent could 80, 81 or 82 be compatible. Against 32 of 100, the corresponding two-sided Fisher P values are 0.155862, 0.195922 and 0.199132. These are sensitivity calculations. Never select a count because its P value is closest to a label.

## Use your own aggregate table

The [synthetic example](../../examples/frequency-audit/frequencies.tsv) shows two exact P boundaries and the effect of trailing zeros. Keep the tab-separated header and supply a distinct identifier for each row. No sample IDs are needed.

```sh
java -jar omicsmatic.jar clone-tracking recurrence-audit --source table --input examples/frequency-audit/frequencies.tsv --comparison-n 201,200,3,4 --scan-max 250 --relax-decimals 0 --out example --no-config --no-log
```

| Field | Required interpretation |
| --- | --- |
| `gene` | Unique nonmissing identifier without whitespace |
| `discovery_n` | Positive number of assessed subjects |
| `discovery_carriers` | Integer in the inclusive range from zero to the sample size |
| `comparison_percent` | Printed percentage from 0 to 100, without the percent sign. Preserve zero to six decimal places. Enter 25.00 for 25.00%, not 0.25. |
| `reported_p` | Rounded two-sided P as a decimal, a strict bound such as `<0.001`, or `NA`. Keep a leading zero and up to 16 decimal places. |

Supply distinct positive denominators in `--comparison-n`. The **first** is the primary denominator. The scan starts at one and ends at the largest supplied denominator unless extended by `--scan-max`. A smaller scan limit is invalid. Omit `--relax-decimals` for no sensitivity analysis. When enabled, the option uses zero to five decimal places only on incompatible primary rows where removing trailing zeros preserves the percentage exactly. For example, 25.00 can be tested at 25, but 25.04 cannot. An empty sensitivity table means no alternative counts were generated.

## Read the output

Start with `WARNINGS.md` and `analysis-status.json`. A successful audit can report incompatible data. On `SKIP3`, supply the missing input. On `FAIL2`, check the header, formatting, options and workbook digest. Correct the problem and retry in a fresh directory.

* `denominators.tsv` counts unique, ambiguous and incompatible genes at each scanned size. The compatible total includes unique and ambiguous rows.
* `counts.tsv` gives inclusive count bounds for each requested denominator. Incompatible rows have zero candidates and missing endpoints.
* `labels.tsv` counts how many possible comparator counts match each reported P alone and how many also match the rounded percentage. These are separate tests of consistency. Rows with no P label are omitted.
* `matches.tsv` shows every P-compatible count and whether its percentage agrees. An upper bound on P can admit many tables, including tables in the opposite effect direction.
* `sensitivity.tsv` gives conditional estimates under relaxed precision. Effects are discovery minus comparison in percentage points.
* The study mode also writes the two original [recurrence tables](aml-recurrence.md). See [cohort comparisons](aml-comparison.md) for primary tests and Table 7.

Both percentages and rounded P labels use decimal half-up rounding. The lower half-step is included and the upper half-step is excluded. For each nonmissing P label the command checks every possible comparator count. It sums integer weights for fixed-margin tables with probability at most the observed probability multiplied by 1.0000001, matching the probability ordering in [R fisher.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/fisher.test.html). A constant outcome has P equal to one. Cutoffs and rounding are checked on the exact ratio before reporting decimal values.

Use this exhaustive procedure on aggregate tables. The scan supports up to one million denominators, 50 million row and scan combinations, and two million detailed count rows. Fisher comparisons require combined sample size at most 100,000. The sum of combined sizes over attempted tests is limited to 50 million. For larger tables split the genes into batches, keep denominator settings fixed and add the per-denominator tallies before comparing totals.

## Independent checks

The [verified results](frequency-audit/RESULTS.json) include the exact workbook and figure hashes. This audit checks the published statistical comparisons. The paper names SAS, R and Spotfire S+ together. It does not identify which package produced each test. Churchill execution, upstream variant calling and the original figure remain unverified.

To repeat the checks using Python 3.11 or later and R, put `java` and `Rscript` on your path or pass `--java` and `--rscript`. The Java command itself needs neither Python nor R.

```sh
python tools/literature/frequency_audit/verify.py --jar omicsmatic.jar --workbook R006.xlsx --out verification
```
