# Compare trait heritability with independent lead counts

The native Java command `ldsc-tools h2-leads` fits the trend in [R042, Supplementary Figure 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM1_ESM.pdf#page=7). It takes one observed-scale LDSC estimate, its standard error and a count of independent GWAS leads per trait. Use `ldsc-tools` to estimate heritability separately. This comparison accepts supplied counts and does not infer independence from raw associations.

**Choose the count source and error bars explicitly.** For [the 249 metabolic traits](https://doi.org/10.1038/s41586-026-10532-5), the figure title says ±1 SE while its caption describes 95% confidence intervals. The 249 bar lengths support ±1 SE. The figure also shows more leads than [Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM3_ESM.xlsx) for 199 traits. Keep the sources separate until the authors clarify the discrepancy.

## Run on a study

Use a tab-separated file with a header, optionally gzip-compressed. Include the six columns below in any order. Extra named columns are allowed. Use a new output directory. To run your own data replace `data/table.tsv` in the second command below.

| Column | Meaning |
| --- | --- |
| `study` | A single study or analysis population throughout the file |
| `trait` | A unique, unpadded trait identifier |
| `n_independent_leads` | Nonnegative integer lead count with the same independence rule for all traits |
| `h2_obs` | Finite observed-scale LDSC estimate, retained even outside [0, 1] |
| `h2_obs_se` | Finite nonnegative standard error on that scale |
| `group` | Trait class for the legend and group means |

Specify at least three traits. Both the lead counts and estimates must vary. Check missing values, zero standard errors and population alignment first. No rows are silently dropped. Use **exit 3** to identify skipped runs and restore the missing input. On **exit 2**, correct the reported choice, schema or value. Retry in a fresh directory. Read `WARNINGS.md` and `analysis-status.json` before using the tables.

## Reproduce the study comparison

Only the verification and example preparation step requires Python 3.11 or newer, openpyxl, pypdf and Rscript with base R. From the repository root, substitute the path to your executable JAR. The [verifier](../../tools/literature/ldsc-leads/verify.py) checks hashes before reading the [three public inputs](../../tools/literature/ldsc-leads/references.json). For an offline comparison supply their directory with `--refs`. Use `--java` and `--rscript` for nondefault executable paths. If dependencies are unavailable, skip verification and use the Java command only with your own reviewed table.

```sh
python -B tools/literature/ldsc-leads/verify.py --jar omicsmatic.jar --out comparison.json --examples data
java -jar omicsmatic.jar ldsc-tools h2-leads --input data/figure.tsv --bars se --out figure-se
java -jar omicsmatic.jar ldsc-tools h2-leads --input data/table.tsv --bars se --out table-se
java -jar omicsmatic.jar ldsc-tools h2-leads --input data/table.tsv --bars ci95 --out table-ci95
```

Open `plot.svg` in a browser. Focus or hover over a point to identify the trait. Read `points.tsv` for the original measurements, both intervals, fitted values and residuals. The `se` bars use one standard error in each direction. The `ci95` bars use the normal 97.5th percentile times the standard error. This choice does not change the regression. `groups.tsv` reports unweighted mean heritability by class.

The fitted line in `summary.tsv` uses ordinary least squares with an intercept and equal weight per trait. `curve.tsv` evaluates the line at 80 equally spaced counts. The shaded band is a pointwise 95% Student t interval for the **fitted mean**, with n − 2 residual degrees of freedom. It is separate from the point bars. Related metabolic traits can be strongly correlated. The conventional regression uncertainty assumes independent residuals of constant variance. Use this trend descriptively and avoid interpreting it as evidence of causation.

## What the two sources show

| Counts used | Range | Slope per 100 leads | Pearson r | R² |
| --- | ---: | ---: | ---: | ---: |
| Workbook S3 | 35–588 | 0.038482 | 0.931568 | 0.867819 |
| Recovered from figure | 35–593 | 0.038033 | 0.925853 | 0.857203 |

The verifier checks all 249 trait identifiers and 18 groups against S1, then checks S3 group means. It calibrates the figure using its labelled grid. Each bar has exactly one match by heritability and SE within 0.00002, independent of drawing order and lead count. Every decoded horizontal coordinate lies within 0.01 of an integer. In `data/counts.tsv`, 50 counts agree and the remaining figure counts exceed S3 by 1 to 12. The sum of these differences is 832 across traits. A variant may contribute to several traits.

Using the recovered counts, the fitted line and both edges of its band agree with the plotted coordinates to within 0.000006 heritability units at all 80 positions. The [independent R checks](../../tools/literature/ldsc-leads/compare.R) cover both inputs and both interval choices. The check reproduces the displayed comparison from released estimates. The original individual-level data and the cause of the differing counts remain outside this check.
