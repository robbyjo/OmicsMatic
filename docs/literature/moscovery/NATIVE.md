# Native MosCoverY coverage and cohort calculations

These commands implement the two numerical stages in the tagged MosCoverY v1 workflow for human exome coverage. The upstream workflow uses mosdepth 0.3.3 with `-m --by` to calculate the median depth over each capture interval. [Author release](https://github.com/ValeraKus/mLOY_Exomes/tree/9244f6760b0a3200ad45389a65798217a05a49dc) · [Source license](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/LICENSE)

## Normalize interval coverage

```text
omicsmatic moscovery normalize --id 007 --regions 007.regions.bed.gz --groups exome_capture_matched_intervals.groups.bed --out normalized-007
```

The regions file has four headerless fields in mosdepth order, chromosome, start, end and median depth. The groups BED has five tab-separated fields, chromosome, start, end, Y indicator (0 or 1), and matching subclass. The release's prepared GRCh38 UK Biobank capture file contains 173 Y targets and 17,031 controls. A different capture design requires its own matched coordinates. Plain text and gzip inputs are accepted. The explicitly supplied sample ID is retained as text, including leading zeros. The original R script derives an integer ID from the filename. [Release normalizer](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/4_NormalizeByGCcontentGroups.R)

1. Join the tables by exact chromosome, start and end. Duplicate coordinates retain every matching combination. Unmatched rows are counted in the manifest.
2. Within each subclass, take the median depth among joined rows whose Y indicator equals zero. Select target rows by the literal chromosome name `chrY`. Divide each target's depth by its matching subclass median.
3. Take the unweighted median of all joined target ratios. No target matches produces an unavailable score. A Y target that joined but has no matched controls produces an unavailable ratio and hence an unavailable score. A positive depth divided by zero yields `Inf`. Zero divided by zero is missing.

`score.tsv` contains `id` and `chrY_norm`. `groups.tsv` gives matched control counts and medians. `targets.tsv` gives each target's depth, denominator, ratio and physical row numbers in both files. Targets are emitted in region-file order and then matching group-file order. The run reports unmatched rows, repeated coordinates and missing or zero denominators. BED starts must be nonnegative and ends greater than starts.

## Estimate cohort-relative quantities

```text
omicsmatic moscovery estimate --scores cohort-scores.tsv --out cohort-estimates
```

Supply one tab-separated table with the header `id` and `chrY_norm`, such as the rows from successive `score.tsv` outputs combined under a single header. Estimates depend on the supplied cohort. Repeated sample IDs retain their original rows and are reported in the warnings. The command subtracts the cohort median and adds 0.5. It takes R type-7 quartiles of those scaled values and calls a row when its value is strictly below Q1 − 1.5 × (Q3 − Q1). A value equal to the threshold receives zero. A missing score prevents the source quartile calculation and returns a diagnostic with exit code 2. An empty cohort with a valid header yields unavailable cohort statistics and zero estimates. [Release cohort analysis](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/6_mLOY_analysis.Rmd)

`estimates.tsv` retains input order and includes raw and scaled scores, `mLOY_bin`, and two labeled quantities. **The last cell-fraction assignment in the v1 notebook overwrites the first two.** At scaled coverage 0.10, the definitions produce different results.

| Output | Definition for scaled coverage x | Value at x = 0.10 |
|---|---|---:|
| `mLOY_CF_script` | The executed code returns x when x < 0.5 and zero otherwise. This can yield negative values. | 0.10 |
| `mLOY_CF_equation` | The printed equation returns one for x ≤ 0, 1 − 2x for 0 < x < 0.5, and zero for x ≥ 0.5. | 0.80 |

`cohort.tsv` gives these fields in order: `samples`, `median_raw`, `q1`, `q3`, `iqr`, `threshold`. The original adapter labels the same six quantities `n`, `median_raw`, `q1_scaled`, `q3_scaled`, `iqr_scaled`, `threshold`. Both use scaled coverage for the quartiles, IQR and threshold. Identify the definition used when reporting the cell fraction.

## Numerical verification

The verifier runs the unmodified v1 normalizer and both original R Markdown calculation chunks. It also reconstructs every matched target ratio independently using its input row keys. Controls exercise the full release panel, duplicates, missing controls, chromosome naming, zero denominators, strict thresholds, ties and both fraction definitions. Supply measured coverage and its matching groups with `--measured`. [Qualification driver](../../../tools/literature/moscovery/native_qualify.py)

Across 12 normalization runs, all individual target ratios matched the independent coordinate-join calculation exactly. Finite sample scores agreed with the original R script within 4.45 × 10⁻¹⁶. The public HiFi control covered 101 intervals and returned a finite score. The full measured SureSelect v5 panel returned a missing score. Removing its single orphan subclass left one target with zero depth and a zero control median, so that 214-target sensitivity also returned a missing score. Eight cohort controls covered threshold equality, singleton and empty cohorts, ties, an infinite upper tail, and the original failure on missing input. Finite exported cohort fields agreed within 1.12 × 10⁻¹⁶. [Numerical comparison receipt](NATIVE-QUALIFICATION.json)
