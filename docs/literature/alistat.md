# Alistat family statistics

[P017, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/#Par45)
reports three statistics for existing family alignments. The authors give
no version or command. We used the full pairwise calculation in
[SQUID Alistat 1.9g](https://manpages.debian.org/bookworm/biosquid/alistat.1.en.html)
as the comparison because its three fields match the reported operations.
The Java implementation needs no external program or download.

## Summarize aligned rows

```text
java -jar omicsmatic-0.4.1.jar alistat summarize --input matrix.afa --pairs yes --out report
java -jar omicsmatic-0.4.1.jar alistat summarize --manifest families.tsv --out batch
```

Supply one already aligned FASTA file or a tab-separated manifest with
columns `family` and `input`. Use a unique family name for each file. Paths
are relative to the manifest. A single input uses the family label `input`.
Both input modes support gzip by filename suffix. Each file must have equal
width rows and unique identifiers in the first field of the FASTA title.
The [shared reader](../../src/main/java/org/jlinalg/sequence/MafftSequences.java)
allows wrapped rows of printable ASCII characters with up to 10 million
characters per row and 100 million cells per matrix.

* `summary.tsv` gives one row per family. Identity equals the number of
  identical, nongap columns divided by the shorter ungapped length.
  Comparison ignores case. The gap symbols are `-`, `.`, `_` and `~`.
  A zero denominator contributes zero, with a warning. The average is
  the unweighted mean over all unordered pairs. The most related and
  most unrelated values are the largest and smallest pair scores.
* **Most distant member** means the row whose closest match scores lowest.
  It need not belong to the least similar pair. For example, four rows
  with best matches of 80%, 80%, 80% and 70% give 70% for this field,
  even if the lowest single pair is 50%.
* `members.tsv` gives the best and worst nonself match per row, keeping the
  first partner in input order on ties. All members tied for most distant
  are flagged. Java explicitly assigns partners even when all comparisons
  are identical or zero. The reference verbose report can leave a partner
  unassigned or carry one over in these cases.
* `--pairs yes` adds `pairs.tsv` with exact match counts, denominators and
  fractions to three decimals. Indices start at one. Rows are ordered by
  the later index, then the earlier one. The report can grow quadratically.
  The default omits it. All pairs are still evaluated without retaining a
  square matrix. Batch runs also record `input-sha256.tsv`.

Results follow the reference's single-precision pair and lower-triangle
sum order, with percentages rounded to whole numbers for the summary.
The program warns if summing the pair scores in double precision changes
the displayed percentage. It does not sample pairs or construct alignments.

## Aggregate reported family percentages

```text
java -jar omicsmatic-0.4.1.jar alistat aggregate --input batch/summary.tsv --out totals
java -jar omicsmatic-0.4.1.jar alistat aggregate --input FESNov_fams_stats.tab --column id --out published
```

This separate OmicsMatic calculation gives each family row equal weight.
Use one row per family with an integer percentage from 0 through 100.
The default column is `average_identity_pct`. The outputs are
`aggregate.tsv` and `histogram.tsv`. Only an explicit `NA` accompanied by
`status=NO_RESULT` is excluded. Check the exclusion count.

**Review WARNINGS.md and analysis-status.json before interpreting totals.**

* **NO_RESULT (0)** marks a singleton or no usable family. Singletons keep
  their lengths and show `NA` for identities. The original prints a nonfinite
  mean and default extrema for this case. Other families can still succeed.
* **SKIP3 (3)** means files were unavailable. Restore all required inputs.
* **FAIL2 (2)** means invalid options, input or destination. Check the named
  file, alignment widths, uniqueness and percentages. A failed batch publishes
  no partial reports. Use a fresh directory for every retry.

## Verification

Run [verify.py](alistat/verify.py) with Python 3.9+ and an installed SQUID
Alistat 1.9g for the first step. Transfer the JSON if the Java host differs.

```text
python3 verify.py --reference /path/to/alistat --out reference.json
python3 verify.py --java java --jar omicsmatic-0.4.1.jar --baseline reference.json --out comparison.json
```

The [Debian Bookworm build](https://packages.debian.org/bookworm/biosquid)
1.9g+cvs20050121-12 agreed on 18 synthetic matrices and 26,081 reported
pair scores. The check also covers summary values, the four-row verbose
example, and the separately handled singleton values.

To check the published distribution, use [verify_study.py](alistat/verify_study.py)
with Python 3.11+, openpyxl, the [Zenodo family table](https://zenodo.org/records/10242439)
and the [Figure 1 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10849945.1/41586_2023_6955_MOESM19_ESM.xlsx).
The script checks both file hashes before reading the data.

```text
python3 verify_study.py --jar omicsmatic-0.4.1.jar --table FESNov_fams_stats.tab --workbook 41586_2023_6955_MOESM19_ESM.xlsx --out study.json
```

All 84 nonempty bins matched between the Java result, column `id` of the
published statistics and `av_id` of sheet `1C`. Across 404,085 family rows
the mean was 62.72857195887004%, which rounds to the
[reported 62.7%](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/#Par12).
This comparison verifies the distribution of reported family averages.
The original individual alignments and their extrema were not reconstructed.
