# Check protein-group error rates and select rows for quantification

[Recalculate scores from peptide error probabilities](protein-peptide-score.md) with `protein-groups score` when paired exports are available. Review the original columns and the effects of shared peptides.

Use `protein-groups fdr` on an existing MaxQuant table when you need a score cutoff, an audit of reported ratios, or a full-width table for [TMT quantification](protein-groups.md). The command runs in Java. It requires no licensed runtime.

**Check the search population first.** Supply forward and reverse groups from the same search with equal target and decoy database sizes. Removing decoys, filtering contaminants early or combining unrelated searches changes the ratios. An already filtered export can only describe the groups it retained. These checks cannot recover discarded candidates or verify the original search FDR. MaxQuant execution remains skipped.

## Run

```sh
java -jar omicsmatic.jar protein-groups fdr --input refs/proteinGroups.txt --out baseline
java -jar omicsmatic.jar protein-groups fdr --input refs/proteinGroups.txt --plus-one yes --out corrected
java -jar omicsmatic.jar protein-groups fdr --input refs/proteinGroups.txt --fdr 0.005 --out stricter
```

Use a tab-delimited file, optionally gzip-compressed. Required headers are `id`, `Score`, `Reverse`, `Potential contaminant` and `Only identified by site`. IDs must be unique. Each flag is either `+` or empty. By default use finite nonnegative scores for scored rows. Use `--signed-scores yes` for finite scores that may be negative. Larger values still rank higher and site-only flags still exclude rows. The optional `Q-value` column must contain values between zero and one throughout. All other columns pass through unchanged for selected rows.

1. Inspect `curve.tsv` in descending score order. All identical numeric scores enter together. Site-only rows are excluded before counting. Contaminants count toward the rates. The cumulative counts are reverse groups D and forward groups T. The raw ratio is D/T. Use `--plus-one yes` for the alternative estimate (D + 1)/T. Both ratios are undefined at T = 0.
2. Each computed `q_value` is the smallest estimated rate at this or any less stringent threshold, capped at one. The entire score block passes if this value is at most `--fdr` (default 0.01). Reported values do not determine acceptance. Estimates assume a single comparable score scale and search population.
3. Inspect `groups.tsv` in source order. It retains exclusions, flags, the original reported value, the block's raw ratio, the computed q-value and the selection decision. `selected.tsv` retains full original columns for passing forward groups after removing contaminants. It preserves the original reported `Q-value` field. Use the group ID to join the newly computed values.
4. Check `WARNINGS.md` and `analysis-status.json`. With just one scored class the q-values are unavailable and the selection contains only a header. Supply the other class. A missing input returns **SKIP3**. Invalid headers, flags, numbers, settings or a table with no scored groups return **FAIL2**. Correct the issue and rerun with a new output directory.

## Why reported ratios can differ

The [Cox lab's protein-group column definitions](https://github.com/cox-labs/coxdocs/blob/main/output_tables.qmd) describe `Q-value` as the reverse-to-forward group ratio. Printed scores can tie while the reported ratios reflect different ranks. The audit compares the raw running ratio rounded to `--q-digits` significant digits (1–15, default 5, half-even) independently of the selected estimator. The P144 export is consistent with five digits. It does not distinguish rounding rules at exact midpoints.

For example, P144 score 2.1665 contains a reverse group with 5/8,400 = 0.00059524 at printed precision and a forward group with 5/8,401 = 0.00059517. One ordering explains both. For selection, both use the same threshold. `end_match` checks the individual value at the block end. `reported_match` checks the **whole block**.

| Result | What to do |
| --- | --- |
| EXACT | All values agree at the end and admit a common ordering. |
| WITHIN_TIE | A common ordering explains all values. Keep the tie together. The original order remains unknown. |
| MISMATCH | No common ordering fits. Check omitted groups, precision and the export definition. |
| UNRESOLVED | The cumulative forward count is zero or a mixed block exceeds 18 rows. Inspect the underlying unrounded scores. |
| NO_Q | Supply the optional column to check reported ratios. The computed curve is available independently. |
| SITE_ONLY | Review these excluded rows separately. In P144 their score is −2 and their reported value is 1. |

For a block of one class the count sequence is fixed, so the audit compares the entire multiset of reported ratios. Mixed ties use a bounded search through subsets of rows. Each step consumes one row with its own reverse flag and matching ratio. The size limit applies only to that search. Larger ties still receive the full threshold calculation.

## P144 results and TMT handoff

[The Nature Genetics study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/#Sec30) used MaxQuant 1.6.14.0 and reported a 1% protein FDR. The [PXD057390 deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) contains 9,280 protein groups. Excluding 213 site-only rows leaves 8,978 forward and 89 reverse groups at 8,370 different scores. At reported precision, 9,032 ratios match at the end of their block. All 35 remaining rows fit inside 34 ties. No original spectrum search was run.

For the released export, save the [P144 channel assignments](tmt-effects.md) as tab-separated `reporters.tsv`. The pooled channel is omitted. Use your own validated assignment for other studies.

```tsv
sample	group
Reporter intensity corrected 3	group33
Reporter intensity corrected 5	group33
Reporter intensity corrected 7	group33
Reporter intensity corrected 2	control
Reporter intensity corrected 4	control
Reporter intensity corrected 6	control
Reporter intensity corrected 8	group10
Reporter intensity corrected 9	group10
Reporter intensity corrected 10	group10
```

```sh
java -jar omicsmatic.jar protein-groups tmt --input baseline/selected.tsv --design reporters.tsv --out baseline-tmt
java -jar omicsmatic.jar protein-groups tmt --input corrected/selected.tsv --design reporters.tsv --out corrected-tmt
java -jar omicsmatic.jar protein-groups tmt --input stricter/selected.tsv --design reporters.tsv --out stricter-tmt
```

| Threshold on the released groups | Selected | At least one unique peptide | Complete triplicates in at least one condition |
| --- | ---: | ---: | ---: |
| 1% D/T | 8,867 | 8,815 | 8,558 |
| 1% (D + 1)/T | 8,866 | 8,814 | 8,557 |
| 0.5% D/T | 8,671 | 8,624 | 8,417 |

At the default threshold the matrix is byte-identical to running `protein-groups tmt` directly on the deposited export. The comparison covers 77,022 reporter measurements. Changing a threshold is a sensitivity check on the observed groups. This step does not run Perseus significance testing.

## Repeat the comparisons

From the repository root with Python 3.12 or later and a packaged JAR, run the following commands. Only the first downloads data. It retrieves [four pinned P144 files](maxquant-tmt/sources.json) and [five independent control tables](../../tools/literature/ibaq/charge.json). Add `--local DIRECTORY` to the first command to verify and copy previously restored inputs offline. All destinations must be new.

```sh
python tools/literature/protein-fdr/prepare.py --out refs
python tools/literature/protein-fdr/compare.py --refs refs --java java --jar omicsmatic.jar --out study.json
python tools/literature/protein-fdr/controls.py --refs refs --java java --jar omicsmatic.jar --out controls.json
```

The P144 comparison independently enumerates possible placements of reverse groups within each tie and checks all three settings, including every selected cell. The controls check the rates, selection and reported end matches across 5,495 groups and 4,941 thresholds. They record the Java ordering results separately. No control is a substitute for the original P144 search.
