# wg-blimp 0.10.0 statistical reports for R031

These Java operations cover methylation means, the combination of existing numerical reports, coverage matching, browser filters and the descriptive group comparisons in [R031](https://doi.org/10.1016/j.ajhg.2024.04.017). They use anonymous human summary data. They do not perform raw processing, region discovery, genomic annotation, a new t test or clinical interpretation.

**Read WARNINGS.md and analysis-status.json.** SKIP3 means a required file is unavailable. Restore the file where permitted or leave that analysis skipped. FAIL2 means a malformed input, inconsistent setting or destination error. Correct the indicated issue and rerun with a new output directory. Review missing evidence even on exit 0.

Use UTF-8 tab-separated files, optionally gzip compressed. Use the actual JAR name and a new destination. Each identifier starts with a letter or digit and can include dots, underscores and hyphens. Reserve `NA` for missing values and `ALL` for the total axis. Fractions use the 0–1 scale.

## Means from counts

```sh
java -jar omicsmatic.jar wg-blimp metrics --input counts.tsv --axes axes.tsv --out means
```

Supply `sample axis methylated other` with nonnegative integer counts. The optional axes file lists unique requested labels in the `axis` column. Each row contributes its methylated count divided by the sum of both counts. As in [methylationMetrics.R](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/snakemake_wrapper/scripts/methylationMetrics.R), each fraction receives equal weight. The sum of counts per row must fit a signed 32-bit integer. `metrics.tsv` reports all rows per sample, including unlisted axes, then the requested subsets. A zero total propagates NaN into the affected means. An absent subset also has mean NaN.

## Combine numerical reports

```sh
java -jar omicsmatic.jar wg-blimp combine --input regions.tsv --order order.tsv --out regions
```

The order file lists anonymous axes in the `axis` column. These are sorting keys. Supply one row per reported region. Use a separate contrast ID for each comparison.

| Columns | Meaning |
| --- | --- |
| `contrast axis start end` | Anonymous group and interval keys. Start and end are positive integers with both endpoints included. |
| `num_cpgs diff` | Positive site count and signed effect between −1 and 1. Use the reported core difference for camel. |
| `qValue tool` | Metilene q or NA. Use NA for camel and bsseq. Caller names are `metilene`, `camel` and `bsseq`. |
| `mean_cov` | Nonnegative reported mean or NA. Set to NA if using a separate coverage table. |
| Optional `min_site_cov` | Lowest site coverage from independent evidence. Leave unknown values as NA. |
| Optional `cohort_a range_a cohort_b range_b` | CTR or CZ and the supplied within-group range for each side. Use NA when unavailable. |
| Optional `t_verified` | For camel, 1 records supplied verification, 0 records failure and NA indicates unknown evidence. |

Use `--coverage coverage.tsv` with columns `contrast sample axis start end coverage` to compute mean coverage. The [coverage join](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/snakemake_wrapper/scripts/dmrAnnotation.R#L17-L29) uses the first exact match per sample and the unweighted mean across samples. A missing observation or value makes that mean NA. Supply `--roster roster.tsv` with `contrast sample` to detect samples missing from every coverage row. Otherwise each contrast uses all its distinct samples from the coverage table. Sample labels may recur across contrasts.

[Combination](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/snakemake_wrapper/scripts/dmrCombination.R#L25-L115) applies an initial inclusive cutoff to bsseq alone. Set it with `--bsseq-min-sites` and `--bsseq-min-diff`. The command uses 5 and 0.20 by default for this study profile. R031 itself lists camel and metilene. The output preserves duplicate regions. Within a contrast, reports sort by supplied axis order, start and end. Unlisted axes share the final rank. Ties follow bsseq, camel and metilene order, preserving original order within a caller. The row number is one-based before filtering.

### Two distinct decisions

- `selected` applies the [browser's inclusive numerical filters](https://github.com/MarWoes/wg-blimp/blob/b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f/shiny/server.R#L118-L125). The study profile uses at least 5 sites, absolute effect at least 0.20, mean coverage at least 5, nonnegative length, and q at most 0.05. Missing q is allowed. Missing mean coverage prevents selection. Set bounds with `--min-sites`, `--max-sites`, `--min-diff`, `--max-diff`, `--min-length`, `--max-length`, `--min-cov`, `--min-q`, `--max-q` and a comma-separated `--tools` list. These settings describe this Java command. They do not assert historical browser settings.
- `methods` reviews the fixed [R031 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179423/) criteria. At least 5 sites, absolute difference at least 0.20, each site covered at least 5 times, CTR range at most 0.30 and CZ range at most 0.15 are required. Metilene requires q strictly below 0.05. Camel requires supplied t verification. Known failures take precedence over missing evidence. The `reasons` column lists both. A bsseq report is outside the paper's caller set. The paper's Results section describes p at most 0.05. A reported q value cannot resolve that discrepancy. The individual range formula and donor pairing could not be established from the published summary tables.

`combined.tsv` includes both decisions. `contrasts.tsv` summarizes all combined rows after the bsseq cutoff, including those outside the browser selection. It gives selected counts, signs, caller counts and signed effect statistics, using the population variance. The absolute mean column averages absolute effects. Length equals end minus start. Inclusive width is one greater.

## Global group comparisons

```sh
java -jar omicsmatic.jar wg-blimp groups --input samples.tsv --out group-summary
```

Use `cohort group sample value include` for Table S2. Supply cohort CTR or CZ, a group label, a unique sample within the cohort and group, a global fraction and an inclusion flag of 1 or 0. `groups.tsv` reports counts, arithmetic means and ranges before and after exclusions. `differences.tsv` subtracts the retained CZ mean from the retained CTR mean, leaving NA when either is absent. This descriptive comparison is separate from the wg-blimp computations. A global sample range cannot establish within-region variation.

## Validation and limits

[Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179423.1/mmc3.xlsx) contains 21 global reports. The verifier applies the article's participant exclusion to three reports. It checks all 45 available numerical group and contrast values. The Java command takes explicit inclusion flags.

[Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179423.1/mmc5.xlsx) has 16,000 reported regions and [Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179423.1/mmc10.xlsx) has 403. Of these, 3,733 are camel and 12,670 metilene. All 54 published effect statistics across nine contrasts agree within 0.00005. Using sample variance would disagree in five contrasts. Keep the supplied S4 labels. Its Diff versus 4C comparison has 5,212 rows and Undiff versus 4C has 5,487. The article describes these two counts in a different order. All 16,403 pass the numerical browser profile. All remain unresolved under the full Methods review because individual minimum coverage and within-region group evidence are absent.

The optional verifier needs Python 3.11 or later, openpyxl, R and data.table. Java usage needs none of those dependencies. If installation or retrieval is unavailable, skip the comparison and record the missing prerequisite.

```sh
python docs/literature/wg-blimp/verify.py --jar omicsmatic.jar --out new-report.json
```

[verify.py](wg-blimp/verify.py) checks SHA-256 before evaluating any upstream code. Supply a flat `--source` folder with workbook names unchanged and upstream paths from SOURCES with slashes replaced by underscores, or allow temporary retrieval. Use `--java` and `--rscript` for custom executables. [reference.R](wg-blimp/reference.R) uses the original means functions and selected numerical expressions for 12 means and 27 combined synthetic rows, including three extra boundary settings. [study.py](wg-blimp/study.py) uses the workbook measurements with anonymous sample keys and artificial interval positions preserving reported lengths. These comparisons do not execute the complete pipeline, GenomicRanges construction, annotations or the live Shiny application.
