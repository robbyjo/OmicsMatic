# Grouped q-values and replication estimates

Use `qvalue grouped` to fit one complete P-value distribution for each distinct combination of labels. Examples include separate cell types, chromosomes, sex strata or ordered discovery and replication pairs. The calculations run in Java. Install R only to check results against the authors' software.

**Choose the families before examining significance.** Supply all eligible tests in each family. A table containing only discoveries cannot recover the original null proportion. A per-family threshold does not control the false discovery rate over the union of all families.

## Try it

Save the tab-separated example as `replication.tsv`. Replace `omicsmatic.jar` with your executable JAR.

```tsv
cell	cohort	id	p
T	A	v1	0.01
T	B	v1	0.01
T	A	v2	0.50
T	B	v2	NA
T	A	v3	0.15
T	B	v3	0.90
```

```sh
java -jar omicsmatic.jar qvalue grouped --input replication.tsv --group-columns cell,cohort --id-column id --lambda .5 --lfdr-out false --fdr-level .05 --comparison lt --out discoveries
```

Family A has three observed tests. One reaches λ = 0.5, giving π₀ = (1 / 3) / (1 − 0.5) = 2 / 3. Family B has two observed tests and π₀ = 1. Both call v1 at q < 0.05. The missing B result stays in its original row.

## Choose the analysis

| Option | Effect |
| --- | --- |
| `--mode estimate` | Default. Estimate π₀, report π₁ = 1 − π₀, compute q-values and local FDR. Set `--lfdr-out false` for q-values alone. |
| `--mode pi0` | Estimate the null and non-null proportions without computing q-values or densities. |
| `--mode lfdr` | Report local FDR with an estimated or supplied π₀. Filter the `lfdr` column directly for local FDR decisions. |
| `--mode truncp` | Scale the observed P values in each family by that family's maximum before estimation. A zero maximum cannot define the scale. Use only when the study design warrants it. |
| `--fdr-level .05` | By default `significant` tests q ≤ 0.05. Use `--comparison lt` for q < 0.05. Selection uses the unrounded q-value. |
| `--contiguous true` | Keep one family's data and a set of completed keys. A repeated block stops the batch. By default interleaved keys are accepted and data for all families stay in memory. |
| `--min-rows N` | Require N original rows before dropping missing P values. Groups below the threshold remain in the output with status `BELOW_MIN_ROWS`. |
| `--replace-zero true` | Fit exact zero P values as the smallest positive normal double. The original P is retained. Use only for workflows that specify this substitution. |

Use a plain or gzipped TSV with unique headers. The default P column is `p`. Set `--p-column` to change it. Specify grouping headers in order, separated by commas. Key values are exact strings. Blank, padded, `NA`, `NaN` and `.` keys fail validation. Use unambiguous labels for these groups. Missing P values may be blank, `NA`, `NaN` or `.`. Infinite and out-of-range values fail the batch. Repeated identifiers are allowed. With no ID column, IDs are the one-based input row numbers.

The default λ grid runs from 0.05 to 0.95 by 0.05. Use `--lambda` with one value or at least four distinct values in [0,1). Multi-value estimation defaults to a smoother with three degrees of freedom. Use `--pi0-method bootstrap` for the closed-form bootstrap estimator. Use `--pi0 VALUE` to supply a fixed proportion instead of estimating one. For additional density and positive FDR options run `qvalue grouped --help`.

## Read the output and resolve warnings

* `families.tsv` maps the one-based family number to the original labels in first-appearance order. A conflicting header gains a `group.` prefix. Compare input `rows` to observed `n`. The maximum P and largest passing P are on the input scale. Inspect `status` and `diagnostic` before using any estimate.
* `rows.tsv` preserves row order, IDs and original P values. Join by family number. Missing or unavailable results are `NA`. An undefined positive-FDR calculation at zero retains `NaN`.
* `lambda.tsv` reports raw and, when available, smoothed estimates for each λ. The family mean of the raw curve can exceed one. It is distinct from the fitted π₀. A supplied π₀ produces no curve.
* **Exit 2** means the inputs, options or estimator failed. Check the full P-value distribution and any missing high P values. Correct the problem and retry with a fresh directory. **Exit 3** means a required input is unavailable. Restore it if permitted or skip the analysis.
* By default, a failed estimate stops the entire batch. Use `--on-error report` to retain the other fits, with missing estimates for failed families. This option permits a completed run with warnings even if no family was estimable. Check `WARNINGS.md`, `analysis-status.json` and every family status. Invalid input still stops the batch.
* **R002 heatmap only.** `--mode pi0 --pi0-method bootstrap --on-error r002` records π₁ = 1 only on estimator error. π₀ remains unavailable. `FALLBACK_PI1_ONE` must never be interpreted as evidence of replication. No other mode substitutes an estimate.

## Map the study procedures

The [catalog](catalog-20261224/tool-uses.tsv) records 17 qvalue uses in eight studies. Choose the grouping appropriate to the actual analysis. The following instructions cover prepared P-value tables.

* **P073.** For the [AIDA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/), keep complete gene-level beta-adjusted discovery P values within cell type. Use strict q < 0.05 for the discovery cutoff. For replication, use `--mode pi0 --group-columns cell,source,selection --on-error report` on finite external P values. Keep lead-only and all-signal analyses separate.
* **P090 and P104.** For [cardiomyopathy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/) use one complete GWAS per phenotype and q < 0.01. For [brain replication](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) group matched replication tests by ordered dataset pair. Neither command selects loci or matches variants.
* **P203.** Fit the twelfth input column separately for [eQTL chromosomes 1–22 and X](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/robust%20eQTL/FDR.r#L1-L6) and [sQTL autosomes](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/robust_sQTL/FDR.R#L2-L7). Keep nonmissing q-values for the downstream export. For [sharing](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/pi1.r#L9-L13), use the first column and `--mode pi0 --lambda .1,.2,.30000000000000004,.4,.5,.6,.7000000000000001,.8,.9`. This preserves R's binary thresholds for equality tests.
* **P213.** For the [density plots](https://github.com/ballouzlab/sex_diffs/blob/288aed6bfe9e3e85cdd2956612e4f2db553047d3/bin/sex-specific_cis-eQTLs_at_the_single-cell_level/autosomes/additional_statistical_assessment/stats2_pvalue_density_plot.R#L29-L55) group by candidate file, use the default full fit with `--min-rows 21 --on-error report` and read `mean_pi0_lambda`. Keep male and female analyses separate. For the within-gene interaction workflow use `qvalue gene-interactions`.
* **R002.** The [heatmap](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/scripts/CalculatePi1_PlotHeatmap.R#L69-L108) needs empirical P values already calculated with the correct null distribution for each sample count. Group by ordered phenotype pair. The [QTLtools workflow](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/scripts/AddQvalueToQTLtoolsOutput.R#L24-L32) instead starts with complete cases, uses beta-adjusted permutation or nominal P values and rounds q to five significant digits on export. The Java command preserves full precision.
* **R043.** For [discovery](https://github.com/wtsi-hgi/QTLight/blob/4bbe1d0d2b6b2162a44ff0f3dc50a1d63bd62ac6/bin/tensorqtl_analyse.py#L267-L281) use one annotation per family, remove missing permutation estimates, and specify `--lambda .85 --lfdr-out false`. For [replication](https://github.com/andersonlab/pi1_pairs/blob/af1a823ce926638010e05bbf09a6572bc2b66ca0/scripts/functions.r#L53-L72) use finite matched P values and the full fit with `--replace-zero true --on-error report`.
* **R048.** Use `--mode lfdr` on each complete adjusted heterogeneity P distribution. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) also requires upstream adjustments and downstream weighting.

## Verification

The [comparison results](qvalue-grouped/RESULTS.json) include checks of Hedenfalk expression P values, synthetic families, and 86 AIDA Figure 3 families in two overlapping analyses. In 20 families the largest observed P fell below the default grid maximum. Java and R both reported failed estimates. The other 66 estimates agreed within 1.33 × 10⁻¹³ in π₁. The individual results describe these public subsets only.

To repeat the comparisons, put the two unmodified files under their original filenames in `references`. Use the recorded SHA-256 digests in the results. The [qvalue 2.30.0 source](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.16/bioc/src/contrib/qvalue_2.30.0.tar.gz) provides the R functions and Hedenfalk data. The [AIDA workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631754.1/41588_2024_2019_MOESM6_ESM.xlsx) contains the replication P values. The numerical check requires Python 3.11+, openpyxl and R with current density coordinates (4.4 or later). If installation is unavailable, skip that comparison. The separate memory test needs only Python and Java.

```sh
python -B tools/literature/qvalue_grouped/verify.py --source references --jar omicsmatic.jar --out comparison
python -B tools/literature/qvalue_grouped/stress.py --jar omicsmatic.jar --out scale-check
```

## Correction to the earlier AIDA comparison

**Discard the six GTEx LCL π₁ estimates of zero from the earlier OmicsMatic check.** The original workbook's GTExLCL_pval column first contains data at record 9,422. The [readxl default](https://readxl.tidyverse.org/reference/read_excel.html) guesses from at most the first 1,000 records. With readxl 1.6.0, this produced a logical column without warning. Comparing the same workbook with five explicitly numeric P columns changed all 543 observed values in this column. The other four columns were unchanged. Repeating the earlier import reproduced the six zeros. The corrected numeric import and the direct workbook check agreed. This corrects a software import error in our analysis.

| Cell type | All signals, n | π₁ | Rank zero, n | π₁ |
| --- | ---: | ---: | ---: | ---: |
| IGHMhi memory B | 119 | 0.649763 | 102 | 0.614760 |
| IGHMlo memory B | 218 | 0.809584 | 183 | 0.768763 |
| Naive B | 206 | 0.666663 | 179 | 0.612375 |

Keep the two selections separate. These values summarize subsets of public Figure 3 data and cannot establish the original study's full replication results.

To check spreadsheet typing independently, run the following after `verify.py` with R and readxl installed. The first command checks cell names, observed counts, rank selection and every numeric P value against the Python reader. It writes column diagnostics and two input vectors. The next commands compare the effects of the two import methods using the verified R source functions.

```sh
Rscript --vanilla tools/literature/qvalue_grouped/check_workbook.R references/41588_2024_2019_MOESM6_ESM.xlsx comparison
Rscript --vanilla tools/literature/qvalue_grouped/oracle.R comparison/source comparison/workbook/explicit.tsv comparison/workbook/explicit pi0
Rscript --vanilla tools/literature/qvalue_grouped/oracle.R comparison/source comparison/workbook/inferred.tsv comparison/workbook/inferred pi0
```
