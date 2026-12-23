# Count recurrent genes across patients

[Compare discovery and comparator cohorts](aml-comparison.md) and audit the Table 7 patient tally.

The [R006 AML study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) counted a gene as recurrent when at least two distinct patients had qualifying protein-altering, nonsynonymous variants. A patient with multiple qualifying observations in a gene counts once. These Java 17 commands work with reviewed human observations or the published workbook.

**Confirm cohort membership and coverage first.** The workbook provides frequencies. It cannot establish the original per-patient assignments, the membership of the two patients excluded from recurrence selection, or the complete false-positive exclusion list. Both commands skip Churchill. They do not call variants, predict clones or provide clinical interpretations.

## Check the original paper

Save the [original public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) as `R006.xlsx` without resaving it in a spreadsheet editor. Supply the JAR from this revision in place of `omicsmatic.jar`. Use a new output directory each time.

```text
java -jar omicsmatic.jar clone-tracking recurrence-table --input R006.xlsx --out published --no-config --no-log
```

The command checks SHA-256 against the original workbook, reads Tables 1 and 3 and writes `frequencies.tsv` and `summary.tsv`. It tests every possible whole-patient count against the percentage as displayed to two decimal places. The output preserves the underlying cell values. A compatible count is conditional on that precision and the stated denominator.

| Check | Result |
| --- | ---: |
| Published discovery genes, 100 patients | 162 |
| Discovery frequency at least 4% | 33 |
| Comparator genes consistent with at least two of 323 patients | 42 |
| Consistent with one patient | 26 |
| Consistent with zero patients | 93 |
| Incompatible with the displayed precision | 1 |
| Genes in the 56-gene panel also listed in Table 1 | 34 |

**Resolve FLT3 before treating comparator counts as exact.** The article reports 43 comparator recurrences. The supplement gives FLT3 as 25.00% of 323. Neither 80 nor 81 carriers would give that displayed percentage. This is well above the frequency of a singleton, but the original numerator cannot be recovered. The output marks it `INCOMPATIBLE` and leaves the count `NA`. Confirm the denominator and unrounded value with the authors. The 34 overlapping gene names cannot establish how many patients had no panel hits.

[Check the rounding sensitivity](frequency-audit.md) at alternative denominators. The original FLT3 result remains missing under the stated precision.

## Count reviewed observations

Use three UTF-8 TSVs with the exact headers shown. Keep all data and outputs private. Use opaque identifiers without whitespace. Use 0 or 1 for flags. The following example is synthetic.

In `subjects.tsv`, include each assessed sample once, including samples without retained events. Use the same patient ID across a person's samples. Each patient must have one cohort and a consistent eligibility flag. Include at least two recurrence-eligible patients per cohort. The optional comparison cohort uses the same gene list. Each patient must have a unique ID across the entire study.

```tsv
sample	patient	cohort	frequency_only
s1	p1	discovery	0
s2	p1	discovery	0
s3	p2	discovery	0
s4	p3	discovery	1
s5	p4	discovery	0
s6	p5	comparison	0
s7	p6	comparison	0
```

In `genes.tsv`, supply all assessed genes. Set `exclude` for genes removed after review and `panel` for membership in a separate panel. Confirm that **every included gene was assessed for every patient**. An absent event counts as zero. If coverage is incomplete, restrict the data to an assessed cohort or analyze complete subsets separately. Excluded genes contribute to neither recurrence nor panel totals.

```tsv
gene	exclude	panel
A	0	1
B	0	1
C	1	0
D	0	0
```

In `events.tsv`, provide one row per sample, event and gene. Resolve duplicate transcript annotations first. Give variant allele fractions from zero through one. A qualifying observation must pass review for a nonsynonymous protein-altering consequence and have VAF at least 0.02. Blank values, missing flags and unknown IDs fail validation.

```tsv
sample	event	gene	vaf	protein_altering
s1	e1	A	0.02	1
s2	e1	A	0.03	1
s4	e2	A	0.35	1
s1	e3	B	0.14	1
s3	e4	B	0.11	1
s4	e5	B	0.1	1
s5	e6	C	0.25	1
s5	e7	D	0.019	1
s6	e8	B	0.06	1
s7	e9	B	0.21	0
```

```text
java -jar omicsmatic.jar clone-tracking recurrence --input events.tsv --subjects subjects.tsv --genes genes.tsv --out counted --no-config --no-log
```

- `review.tsv` assigns each input observation to the first applicable category in order of gene exclusion, consequence, low VAF and retention.
- `genes.tsv` keeps raw totals for every included gene in each cohort. For A, p1 occurs twice and p3 is frequency-only. Two discovery patients carry A but only one establishes recurrence eligibility. B qualifies through p1 and p2. Its frequency is 3/4 after including p3. It has one comparison carrier.
- Use `discovery_selected=1` for the Table 1 selection rule. A gene seen only in the comparator cannot enter that set. `selected_ge4pct` combines discovery selection and the full-cohort frequency in the indicated cohort. The comparison cohort can be omitted.
- `summary.tsv` counts distinct patients for the supplied panel across all included panel genes, independent of discovery selection. With no assessed panel genes, both panel counts are `NA`. A patient without a reported hit cannot be called clinically negative from this summary.

For R006 use pretreatment data. Keep relapse observations separate. Follow [Extended Data Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/pdf/#page=17) and Table 1 footnote a. The 98 eligible patients determine which genes enter the study list. The two hypermutated patients contribute to the reported frequencies over all 100. Use the reviewed exclusion list for genes with high false-positive rates. The [exome screen](clone-tracking.md) has additional SNV-specific conditions. Do not apply those conditions automatically to other variant classes or to the targeted panel.

**Read WARNINGS.md and analysis-status.json.** SKIP3 indicates an unavailable file or missing roster. Restore it and rerun. FAIL2 covers invalid input, missing required command options such as `--input`, wrong workbook hashes and conflicting identifiers. Correct the input before retrying. A NO_RESULT warning means no discovery gene met the recurrence rule. Check `review.tsv` and assessment coverage before using zero counts.

## Reproduce the checks

The [aggregate checks](aml-recurrence/RESULTS.json) distinguish the published frequencies, an independent repeat-sample example and a synthetic test of both cohorts. The [verifier](../../tools/literature/aml_recurrence/verify.py) uses Python 3.10+ with the standard library. Put the workbook, the public MesKit [event table](https://raw.githubusercontent.com/bioc/MesKit/508bb658848a0853e694e25ca20cdaca722b6d25/inst/extdata/CRC_HZ.maf) and [sample mapping](https://raw.githubusercontent.com/bioc/MesKit/508bb658848a0853e694e25ca20cdaca722b6d25/inst/extdata/CRC_HZ.clin.txt) in `sources`. Run from the repository root in a private workspace.

```text
python tools/literature/aml_recurrence/verify.py --source sources --jar omicsmatic.jar --out checks
```

The MesKit example uses a fixed set of seven coding consequence labels for the numerical check only. Of 38,337 observations in 57 samples from six people, 8,178 passed the example filters. Those represented 2,647 distinct patient–gene pairs. Counting separate people identified 244 recurrent genes. Counting separate samples instead would add 1,117 genes whose qualifying observations came from just one person. These are independent human colorectal data. No AML patient results are inferred. The separate simulation checks 423 fictional patients, including two who contribute only to frequencies.
