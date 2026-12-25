# Repeated measurements and comparisons against a control

`factorial repeated` fits complete blocks in Java. Use one row for each subject and visit. Subject IDs supply the pairing even when the table is out of order. Use a different subject ID for each independent unit. Technical replicates must be resolved before the analysis.

**Choose the study design before selecting the comparisons.** For incomplete visits, see [mixed models](factorial-mixed.md). For independent samples, see [ordinary factorial analysis](factorial.md). The default remains a two-way design with no follow-up tests.

## One repeated factor

Save this plain UTF-8 TSV as `visits.tsv`. The units are illustrative.

```text
subject	B	value
s1	start	5
s1	day2	6
s1	day7	8
s2	start	8
s2	day2	10
s2	day7	10
s3	start	7
s3	day2	11
s3	day7	12
s4	start	3
s4	day2	4
s4	day7	9
```

```sh
java -jar omicsmatic.jar factorial repeated --design one-way --input visits.tsv --correction gg --compare B --control start --adjust dunnett --out control
java -jar omicsmatic.jar factorial repeated --design one-way --input visits.tsv --compare B --adjust sidak --out all-pairs
```

Supply only `subject`, `B` and `value`. B may denote any repeated condition. Each subject must have exactly one finite value per level. The omnibus test separates between-subject variation from the residual. For N subjects and b levels the uncorrected numerator and denominator degrees of freedom are b−1 and (N−1)(b−1).

## One between-subject factor and one repeated factor

Use the [matched table layout](factorial.md#repeated-measurements) with columns `subject`, `A`, `B`, `value`. A is constant for a subject. Groups can have different sizes. Compare B levels within each group, or independent groups at each visit.

```sh
java -jar omicsmatic.jar factorial repeated --input matched.tsv --compare B-within-A --adjust holm-sidak --out paired
java -jar omicsmatic.jar factorial repeated --input matched.tsv --compare A-within-B --control reference --family joint --adjust holm --out between
```

Use `--control` to compare each other level with a specified label of the compared factor. Otherwise the first label is the earlier one in Java string order. The estimate is first minus second. For one-way tests the stratum label is B.

### How the error term changes

| Option | Omnibus test | B comparisons in matched subjects | A comparisons at a visit |
| --- | --- | --- | --- |
| `--correction gg` (default) | Greenhouse–Geisser for terms involving B | Paired t, using each subject’s difference | Welch t with visit-specific variances |
| `--correction none` | Assumes sphericity | Pooled within-subject residual | Pooled within-cell error across visits |

The epsilon correction applies only to omnibus degrees of freedom. Paired tests use the number of pairs minus one. Under sphericity the B comparison variance is twice the within-subject mean square divided by the group size. For A comparisons, divide the summed subject and residual error sums of squares by their summed degrees of freedom. Multiply this mean square by the sum of the two reciprocal sample sizes. These choices follow the [GraphPad repeated measures guide](https://www.graphpad.com/guides/prism/latest/statistics/stat_multiple_comparisons_after_rep.htm) and [pooled-error formulas](https://www.graphpad.com/support/faqid/1265/).

### Families and intervals

* `--family separate` adjusts within each stratum. `--family joint` combines all the chosen comparisons across strata. The `family` column still identifies the stratum. Check `family_size` for the actual adjustment count.
* `--adjust holm` is the default for follow-ups. `holm-sidak` uses a step-down Šidák correction. Both provide adjusted p-values and pointwise intervals. `none` reports pointwise results.
* `bonferroni` and `sidak` use single-step adjusted p-values and corresponding family intervals. Shared subjects and controls can make contrasts dependent. Check the independence assumption for Šidák methods.
* `dunnett` requires an explicit control and separate B comparisons. It uses the two-sided [shared-control multivariate t reference](https://stat.ethz.ch/CRAN/web/packages/PMCMRplus/PMCMRplus.pdf) with equal replication, correlation 0.5 and common denominator degrees of freedom. With the pooled residual model, the common error scale is estimated from all matched observations. With `gg`, individual paired standard errors differ and the Dunnett calibration is an **approximation**. The command does not estimate a common correlation from the observations. It evaluates up to 128 comparisons in one Dunnett family using deterministic quadrature with a refinement check.
* `--alpha` sets the two-sided interval error rate (default 0.05). Each comparison family can have at most one million rows. Use a prespecified control or revise the design if this limit is exceeded.

Check `anova.tsv` for the omnibus results and `pairs.tsv` for effect estimates, standard errors, degrees of freedom, test statistics, raw and adjusted p-values and interval bounds. The method column identifies the error estimate. No comparisons are requested by default.

**Warnings and errors.** Read `WARNINGS.md` and `analysis-status.json` before interpreting results. Exit 3 means restore a missing input file. Exit 2 means correct malformed data, invalid options or a failed calculation. Check duplicated visits, unmatched IDs, missing values and zero residual or difference variance. Use a new output directory. A failed fit publishes no result tables.

## Paper evidence and checks

* [P005](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823418/) lists one- and two-way repeated-measures ANOVA with Holm–Šidák among its alternatives. Confirm the specific matching and comparison family for each panel before interpreting it.
* [P048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779626/) specifies repeated one-way ANOVA with Šidák adjustment for Extended Data Figures 4f and 6f. Its attached workbook covers main figures 2–5. We used numerical controls for this design.
* [P034](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/) specifies Greenhouse–Geisser and Dunnett comparisons. Using the [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11779642.1/41586_2024_8305_MOESM4_ESM.xlsx), we treated each row as a matched block across C1D1, C1D2, C2D1 and C3D1 and compared each later column with C1D1 on the supplied scale. The sheets lack independent subject identifiers. Never match rows between sheets.

**One P034 denominator remains unresolved.** The CXCL9 sheet has 79 complete rows, consistent with [Figure 4c](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/figure/Fig4/). The CXCL10 sheet has 74 rows (64 + 10), while [Extended Data Figure 4a](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/figure/Fig9/) gives 75. All six calculated comparisons agree with the printed thresholds or rounded p-values. The count discrepancy and exact historical Prism settings remain open. Confirm the original row identities and sample counts before claiming full reproduction.

### Reproduce the validation

See the [result summary](repeated-comparisons/RESULTS.json). Run from the repository root. Supply full executable paths, a JAR and two new work directories. Base R is required for the independent reference checks. The workbook check uses Python with openpyxl and verifies its source hash. To use a downloaded copy, add `--workbook PATH`. Keep scratch tables private and remove them after validation.

```sh
python -B tools/literature/repeated_comparisons/compare.py --java JAVA --jar JAR --rscript RSCRIPT --work SIM --out sim.json
python -B tools/literature/repeated_comparisons/check_p034.py --java JAVA --jar JAR --rscript RSCRIPT --work P034 --out p034.json
```
