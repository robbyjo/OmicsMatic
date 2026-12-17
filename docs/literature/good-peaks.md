# GoodPeaks comparisons for P163

[Taylor et al.](https://www.nature.com/articles/s41588-024-01911-7) used GoodpeaksScript for single-observation comparisons and also described GoodpeakAnalysis after separate normalization. The authors used DiffBind with DESeq2 for replicated comparisons with n > 2. The native `good-peaks` command implements the descriptive numerical filters in [GoodpeaksScript.R v1.0.0](https://github.com/steidl-lab/rePU.1sitioning/blob/b31e38111237040b645deb1c23d9dc971b867727/GoodpeaksScript.R#L125-L152). It produces no p-values or false discovery rates.

**Use two separate input tables.** The script filters individual scores before pooling. The second stage takes already pooled totals and maxima. Changes in the first threshold can change the groups themselves. Never apply the first filter to a pooled total or use `scores.tsv` as the input to `compare`. This command does no primary processing, pooling, alignment, normalization, annotation or location analysis.

Each input is a tab-separated table with headers. Use unique opaque IDs and finite numbers. Supply totals and maxima on a nonnegative linear scale in matching units. The examples below are synthetic and illustrate the stages independently.

## Choose a profile

Both stages require `--profile`. The columns give thresholds in the order used in the numerical comparison.

| Profile | Original score | Larger maximum | Fold | Source |
| --- | ---: | ---: | ---: | --- |
| `p163` | 7.5 | 3 | 4 | Main paper and first supplied example |
| `script-default` | 50 | 5 | 3 | Function defaults |
| `alternate` | 7.5 | 2.5 | 4 | Second supplied example |
| `chip-note` | 50 | 15 | 3 | Comment on line 189 only |

See the [script examples](https://github.com/steidl-lab/rePU.1sitioning/blob/b31e38111237040b645deb1c23d9dc971b867727/GoodpeaksScript.R#L185-L209). The profile from the ChIP comment is provided for sensitivity checks. The article does not establish that the authors used those specific parameters for every conventional ChIP comparison.

## Screen original scores

```text
id	score
s001	7.5
s002	7.6
s003	21
```

```sh
java -jar omicsmatic.jar good-peaks screen --input scores-input.tsv --profile p163 --out screened
```

`scores.tsv` retains all original rows in order with `keep` or `exclude`. The source tests whether the original score strictly exceeds the threshold. At 7.5 the first row is excluded. There is no test on the arithmetic mean of the two groups.

## Compare prepared summaries

```text
id	VEH_sum	DB_sum	VEH_max	DB_max
r1	0.3	5	0.3	5
r2	12	3	6	3
r3	20	3	5	3
r4	3	18	3	3
```

```sh
java -jar omicsmatic.jar good-peaks compare --input totals.tsv --profile p163 --out compared
```

1. Confirm that the summaries were prepared from the scores retained for this profile. The software cannot verify that provenance from the summary table.
2. The higher of the two maxima must strictly exceed the summit threshold. `summits.tsv` records each decision, including the exclusion of `r4`.
3. For each retained row, divide `max(DB_sum, 1)` by `max(VEH_sum, 1)`. Each side is floored independently. The script uses the sums even though it also calculates means.
4. Compare the base-two logarithm of that ratio with the positive and negative base-two logarithms of the fold cutoff. Larger than the upper bound gives `Gained`, smaller than the lower bound gives `Lost`, and the remainder are `Unchanged`. `changes.tsv` includes the inputs, ratio, `Log2FC` and `Change`. Here the three retained labels are `Gained`, `Unchanged` and `Lost`, respectively.

**Check near-boundary rows when comparing platforms.** At a fourfold cutoff, exact ratios 4 and 0.25 are unchanged. With a threefold cutoff the tested R 4.6.1 build rounds `log2(1/3)` one representable step below `-log2(3)`. The Java implementation also classifies this reciprocal as `Lost` while the ratio 3 is `Unchanged`. No rounding tolerance is added to the decision rule.

## Count an existing classification

```text
id	Change
r1	Gained
r2	Unchanged
r3	Lost
```

```sh
java -jar omicsmatic.jar good-peaks summarize --input labels.tsv --out counted
```

Both `compare` and `summarize` write `summary.tsv` with counts, the number classified and fractions for all three categories. The denominator excludes failed summit checks. Only `compare` recomputes labels. The summary keeps absent categories as explicit zeros. If no rows survive, fractions are `NA` and a warning explains the empty result.

## Diagnose a run

**Read `WARNINGS.md` and `analysis-status.json`.** Exit 3 (`SKIP3`) means an input is unavailable. Restore the named file. Exit 2 (`FAIL2`) means the options, table or execution failed. Check column names, field counts, finite values, IDs, category spelling and the profile. Retry with a fresh output directory. Missing values and malformed rows fail the run without publishing partial tables. A successful run with no passing rows still needs a check of units and thresholds.

## Reproduce the checks

Use Python 3 with its standard library and base R. Supply an existing writable scratch directory. The [verifier](good-peaks/verify.py) reads local copies when available, retrieves missing public inputs and checks all three SHA-256 digests before use.

```sh
python -I -B -X utf8 docs/literature/good-peaks/verify.py --source SCRATCH \
  --rscript /path/to/Rscript --java /path/to/java --jar /path/to/omicsmatic.jar --out new.json
```

The verifier evaluates only the original numerical statements on lines 129, 145 and 148–152 of J. Stauber's [v1.0.0 release](https://zenodo.org/records/13313910), published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). An independent R harness makes single-index selection operate on table rows. It does not run the source file's import, grouping or export code. Each of the four parameter sets is tested on 607 synthetic scores and 1,234 independent synthetic summaries. All masks and 4,587 classifications agreed. The maximum absolute log2 difference was below 10⁻¹⁵.

A separate check reads only the serialized `Change` vector from the [authors' later public table](https://github.com/steidl-lab/rePU.1sitioning/blob/42375e1c12d261d24e9c18bd1f1093e6d07c467f/Data/MOLM13_all_022023_Granges.rds). Java and the original R tabulation both counted 5,318 gained, 6,770 lost and 23,701 unchanged labels. The table does not supply the two totals and maxima needed to recompute these 35,789 labels. The public check therefore verifies the summary only.
