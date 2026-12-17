# EnFusion consensus filtering in R006

Stiff and colleagues combined the reports from seven algorithms to select candidate fusions for review in an acute myeloid leukemia cohort. `study-stats enfusion` starts with one observation per caller and applies the study’s four statistical criteria to exact, user-supplied events. [Supplementary Methods, PDF page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7) · [Nature Genetics article](https://doi.org/10.1038/s41588-024-01929-x)

| Criterion | Pass condition |
|---|---|
| Independent callers | At least three distinct algorithms report the same event. |
| Internal background | Frequency among the laboratory’s internal cancer cohort is strictly below 0.10. |
| Breakpoint separation | On the same chromosome and strand, the breakpoints must be more than 200,000 bp apart. Opposite strands or different chromosomes pass this condition. |
| Read evidence | At least one caller reports four or more supporting reads. |

The source also retains known fusion partners regardless of these four criteria. Supply the ordered pairs used for that review in a separate TSV with columns `gene1` and `gene2`. A listed pair receives the decision `known_pair` and keeps its original criterion results. This mode uses exact ordered partner labels and breakpoints in the supplied reference assembly. The Methods name the list but do not publish its contents or a cross-caller breakpoint reconciliation algorithm. [Supplementary Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7)

```sh
java -jar omicsmatic.jar study-stats enfusion --input calls.tsv \
  --known-pairs known-pairs.tsv --out consensus
```

`calls.tsv` has a header with the following tab-separated columns. Positions are positive and 1-based. Enter a decimal fraction for background frequency, for example 0.04 for 4%. `NA` may be used for either strand, the supporting-read count, or the frequency. The caller must be named.

```text
sample	gene1	chr1	pos1	strand1	gene2	chr2	pos2	strand2	caller	supporting_reads	background_frequency
```

The event key contains the sample, ordered partner labels, both coordinates and both strands. Standard chromosome prefixes, numeric leading zeros and mitochondrial chromosome aliases are normalized. Distinct positions and strands retain separate records. The seven canonical names are Arriba, CICERO, FusionMap, FusionCatcher, JAFFA, MapSplice and STAR-Fusion. The lower- and camel-case spellings printed in Table 4 are accepted. Duplicate records from one caller contribute one vote. The read rule uses the largest single reported support count. The `caller_spellings` column preserves each original spelling. Conflicting background frequencies for one event produce `FAIL2` and identify the source record.

`events.tsv` reports each criterion as `pass`, `fail` or `unknown`. Absent a known-pair override, one failed criterion gives `criteria_failed`, four passes give `criteria_passed`, and the other cases give `incomplete`. For two nearby breakpoints on the same chromosome, knowing both strands can resolve the distance rule. If distance exceeds 200 kb, the result already passes irrespective of strand. `WARNINGS.md` identifies missing evidence and the inputs needed to resolve it.

## What the published data can verify

Use [fusion-reports published](../fusion-reports.md) to count the 49 displayed groups in Supplementary Table 4. In 31 of them columns A through E explicitly span two physical lists. The F59 and F60 list boundary needs special care because F59 has no trailing comma. The groups with three through seven callers number 2, 5, 13, 10 and 19 respectively. All 49 groups reach three callers. No participant count can be inferred.

### Physical-row sensitivity check

Supplementary Table 4 contains 80 rows with caller lists. Its merged cells associate multiple lists with some reported breakpoint pairs. A worksheet-row identifier preserves each list when participant identifiers are unavailable. Across the 80 lists there are 284 caller observations. Eleven rows have one caller, 19 have two, three have three, nine have four and 38 have five. Exactly 50 rows meet the three-caller threshold. The 80 rows cover 29 ordered gene pairs and 34 distinct partner/breakpoint combinations. The distance criterion passes on 75 rows, and five need strand information. The report includes all seven named algorithms. [Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx)

The workbook publishes partner labels, chromosomes, breakpoints and callers. Support counts, background frequencies, strands and membership of the known-pair list remain unavailable. Consequently the overall published retention decision cannot be verified from this table alone. Thirty physical rows have fewer than three callers when separated from their displayed group. These rows alone provide no evidence that the authors invoked a known-pair override. The aggregate caller check uses only the values present in Table 4. [Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx)

Python 3.11 or later can reproduce the worksheet conversion and compare each of the 80 identifier-matched rows across seven analytic fields. The script expands only explicit merged cells and preserves both published partner separators and the original caller spellings when it reads the data. It writes the normalized input table and an aggregate comparison into a new directory. [Table 4 comparison script](../../../tools/literature/statistical_workflows/check_r006_table4.py)

```sh
python tools/literature/statistical_workflows/check_r006_table4.py \
  --workbook 41588_2024_1929_MOESM4_ESM.xlsx --jar omicsmatic.jar \
  --out table4-comparison
```
