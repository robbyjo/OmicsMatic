# How much does the MinDet quantile matter?

On [P230](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/), the first and fifth percentiles
both gave 136 pooled-test passes. **Five comparisons gained a pass and five lost one.**
Check individual rows before concluding that two settings agree.

The paper describes MinDet without giving its quantile or the variance model for
the two-sample tests. The default of 0.01 follows
[imputeLCMD](https://github.com/cran/imputeLCMD/blob/23debc0c095e85072f9d352ec7c531e17a5c70b2/R/impMinDet.R).
The additional settings below are sensitivity checks for this reconstruction.
Choose them independently of the outcomes. The thresholds are nominal, with no
multiple-testing adjustment.

**MaxQuant execution remains skipped.** Supply [the original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc2.xlsx)
or an existing [iBAQ table and design](../protein-groups.md). The Java analysis
uses protein measurements. It performs no spectrum search or protein inference.

## Run a comparison

Use a new directory for each analysis. The second command changes the baseline
for gains and losses.

```sh
java -jar omicsmatic.jar protein-groups p230 --input mmc2.xlsx --mindet-grid 0,0.005,0.01,0.02,0.05,0.1 --out sensitivity --no-config --no-log
java -jar omicsmatic.jar protein-groups ibaq --input sensitivity/p230.tsv --design sensitivity/design.tsv --reference WT --mindet-q 0.05 --mindet-grid 0.1,0,0.01 --out alternate --no-config --no-log
```

- `--mindet-q` sets the primary probability from 0 to 1. Zero selects the minimum,
  one the maximum. At 0.01, `quantiles.tsv` keeps its original `q01` column.
  Other probabilities use `q` and `log2_value`.
- `--mindet-grid` accepts distinct comma-separated probabilities, adds the primary if
  missing and sorts numerically. Every threshold uses the same retained, observed
  log2 intensities in one sample, with [R type 7 interpolation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/quantile.html).
  Previously imputed values are never donors. Tied endpoints retain their exact value.
- Inspect `mindet-quantiles.tsv` for observed counts, missing cells and replacements.
  For `ibaq` without a reference only this grid table accompanies the ordinary outputs.
  Neither option applies to TMT.

## Read the results

With a reference, `mindet-contrasts.tsv` gives each log2 difference (group minus
reference), standard error, degrees of freedom, t statistic and two-sided P value
for pooled and Welch tests. A pass requires an absolute difference of at least
log2(1.5) and P below 0.05. The grid's `*_changed` fields compare decisions against
the primary setting within each model. The ordinary [contrasts.tsv](../ibaq-sensitivity.md)
compares filled and observed-only results.

Check `mindet-summary.tsv` for gains and losses by group. Affected contrasts have
at least one filled cell in either arm. In `mindet-stability.tsv`, filter either
status column for `CHANGES` to locate sensitive rows. `ALWAYS` and `NEVER` apply
only to the settings tested. Keep the full protein group ID, condition and reference
together. The four comparisons share WT measurements.

| Quantile | Pooled pass | Gained | Lost | Welch pass | Gained | Lost |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 137 | 2 | 1 | 105 | 1 | 2 |
| 0.005 | 138 | 2 | 0 | 106 | 1 | 1 |
| **0.01** | **136** | 0 | 0 | **106** | 0 | 0 |
| 0.02 | 139 | 3 | 0 | 106 | 2 | 2 |
| 0.05 | 136 | 5 | 5 | 104 | 3 | 5 |
| 0.10 | 138 | 8 | 6 | 107 | 7 | 6 |

Of 472 protein groups, 168 passed the two-thirds rule in all five conditions.
The 95 filled measurements affected 134 of 672 comparisons. Across the six settings
16 pooled and 16 Welch decisions changed, with 10 in common. These 22 comparisons
involved 16 protein groups. The pooled test passed 130 comparisons at every setting
and Welch passed 98. See [aggregate checks](MINDET.json).

**Read WARNINGS.md before interpreting a result.** Verify sample assignments and
the zero-as-missing convention. A sample with no retained observations stays missing
for preparation and prevents reference tests. Exactly constant arms use their
common value as the mean. At zero standard error the Java convention is t = 0
and P = 1. Inspect the replicates separately in this case.

**SKIP3** means restore missing inputs or verifier dependencies. **FAIL2** means
check the workbook version, sample names, reference and probabilities, then retry
in a fresh directory.

## Independent verification

Use Python 3.10 or newer with openpyxl, Java and Rscript. Save the
[pinned R function](https://raw.githubusercontent.com/cran/imputeLCMD/23debc0c095e85072f9d352ec7c531e17a5c70b2/R/impMinDet.R)
as `impMinDet.R`. The [verifier](verify_mindet.py) checks its SHA-256 before
running [the R comparison](mindet.R), and checks the original workbook hash.

```sh
python docs/literature/ibaq-sensitivity/verify_mindet.py --java java --jar omicsmatic.jar --input mmc2.xlsx --rscript Rscript --mindet-source impMinDet.R --work check-mindet
```

The work directory includes extracted intensities and per-protein results.
Keep it private. Java matched R across 4,032 rows at the original primary and
2,688 rows in the alternate run on the same workbook. The largest absolute
difference across the grid statistics was below 8 × 10⁻¹³.
