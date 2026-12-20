# Exact Fisher tests for rectangular count tables

Use `study-stats fisher-table` for a two-sided test of association with fixed row and column totals. It works in Java without an R installation. For a file of binary comparisons with four count columns, the existing `study-stats fisher --counts a,b,c,d` interface remains available.

## Try the two published comparisons

Save the following tab-separated text as `counts.tsv`. The group names B and C refer to the two workbook columns. The categories in each group follow worksheet order.

```text
TABLE	ROW	COLUMN	COUNT
ELN	B	Favorable	40
ELN	B	Intermediate	25
ELN	B	Adverse	34
ELN	C	Favorable	80
ELN	C	Intermediate	57
ELN	C	Adverse	52
PS	B	1	23
PS	B	2	40
PS	B	3	9
PS	B	4	2
PS	B	5	1
PS	C	1	56
PS	C	2	92
PS	C	3	14
PS	C	4	0
PS	C	5	0
```

Use the path to the executable OmicsMatic JAR in place of `JAR` and choose a fresh output directory.

```sh
java -jar JAR study-stats fisher-table --input counts.tsv --out exact --no-config --no-log
```

Read `exact/fisher.tsv`. The results reproduce two printed values in [R006](cohort-ranks/R006.md), [Supplementary Table 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx). The footnote in A70 specifies the test. The paper names several statistical packages collectively. This comparison cannot identify the authors' choice for either cell.

| Comparison | Cell | Observed group sizes | Missing by group | Feasible tables | Two-sided P | Printed |
| --- | --- | --- | --- | ---: | ---: | ---: |
| 2022 ELN genetic-risk group | D28 | 99 and 189 | 4 and 17 | 4,806 | 0.4485269923694128 | 0.45 |
| Performance status, five categories in worksheet order | D50 | 75 and 162 | 28 and 44 | 9,072 | 0.1156730928569892 | 0.12 |

**Use the counts observed for each comparison.** The group sizes at the top of the sheet are 103 and 206. Treating missing records as a category changes the question. D56 has no published P for the protocol comparison. The verification excludes that row. These aggregate counts cannot establish independence, evaluate matching or support patient-level interpretations.

## Supply your own tables

Use UTF-8 TSV, optionally gzip compressed. Keep the exact header. Use one line per cell, including zeros. Labels must be nonblank with no leading or trailing whitespace or control characters. Write nonnegative base-ten integers without signs, decimals or leading zeros. Tables can be interleaved. The output follows the first occurrence of each table. A count of zero represents an observed zero. This procedure allows any such cell to vary under the null and does not support structural zeros.

* `fisher.tsv` gives the submitted dimensions, total, two-sided P and the conditional probability of the observed table. Both log columns use natural logs. These P values are unadjusted.
* `weights.tsv` gives exact integer numerators TAIL and OBSERVED with a common DENOMINATOR per table. Use the fractions or logs if a floating-point result underflows. For a rounded P of 1, check TAIL against DENOMINATOR.
* `work.tsv` gives active dimensions after dropping empty margins, work units, distinct network states and the number of suffixes accepted or rejected using bounds. A binary table uses a separate recurrence and has zero network states.

**Check the exit code and read WARNINGS.md when present.**

| Signal | What to do |
| --- | --- |
| Exit 0, row marked NO_RESULT | Fewer than two positive rows or columns remain. Check the original groups. Exclude the NA row from downstream testing. Inspect the active dimensions for any all-zero margin warning. |
| FAIL2, exit 2 | Correct duplicate cells, omissions, labels, invalid counts or options. Choose a new output directory. |
| SKIP3, exit 3 | Restore missing input or check the reported resource limit. Retry other complete tables separately. No partial test results or approximate P values are published. |

Each table allows up to 128 rows, 128 columns, 100,000 observations and a default of 10,000,000 work units. One unit is a binomial update, a candidate allocation step, a binary term or a visited branch in the tail calculation. Increase `--max-work` only if the message identifies this limit. The separate 96 MiB estimate covers the network cache alone. The whole batch also needs memory. Keep each file within 500,000 cells and 32 million data characters. Split large batches **between complete tables**. If a single table exceeds fixed limits, choose another suitable exact method for that full table.

## How ties are handled

The [Java implementation](../../src/main/java/org/jlinalg/stats/FisherTables.java) computes the Fisher–Freeman–Halton tail. At each column it counts ways to allocate its entries by multiplying binomial coefficients from the remaining row totals. The product along a path is the observed table's weight. The denominator counts all assignments of the column totals. The solver can transpose a table, so equivalent fractions can use different denominators.

The algorithm shares suffixes with the same sorted remaining margins while counting each labelled allocation. Minimum and maximum possible suffix weights let it reject or accept entire branches. The threshold and weights use integers throughout. The tail includes every table with weight at most that observed, including all exact ties.

**R can include a near tie.** With rows (3163, 3161) and (3163, 3163), Java and exact enumeration give 0.9858149645345377. R 4.6.1 gives approximately 1 because its [binary test comparison](https://github.com/wch/r-source/blob/trunk/src/library/stats/R/fisher.test.R#L186-L188) admits a slightly heavier table at relative tolerance 1e-7. If that convention matters, use the appropriate [R test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/fisher.test.html) and record its version. The check preserves this difference.

## Repeat the independent checks

Use Python 3.11 or later, Rscript and Java. Replace JAVA, JAR, RSCRIPT and WORKBOOK with file paths. Download the linked workbook unchanged. Run from the repository root with fresh report names.

```sh
python tools/literature/fisher_tables/r006.py --java JAVA --jar JAR --rscript RSCRIPT --workbook WORKBOOK --report r006.json
python tools/literature/fisher_tables/compare.py --java JAVA --jar JAR --rscript RSCRIPT --report comparison.json
```

The [study check](../../tools/literature/fisher_tables/r006.py) verifies the workbook digest, counts, printed percentages and P values against independent enumeration, R and the packaged command. The [general check](../../tools/literature/fisher_tables/compare.py) covers 128 small tables, the near tie and a 2 by 6 table with 63,738,149 possible labelled tables. Its independent calculation groups the latter into 118,765 permutation classes. All 130 Java P values agreed with the rational calculations at double precision. Among the 129 comparisons without the known tolerance difference, the largest absolute difference from R was below 2.5 × 10⁻¹².
