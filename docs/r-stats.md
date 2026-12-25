# R stats for omics and GWAS

Use `r-stats` to fit a model to a prepared table, test an association, or combine and adjust results. Commands ending in `-original` call the selected R installation. The remaining commands run in Java. The December 24 catalog has 61 R stats observations across 39 papers. Some sources list several packages without identifying the function used. [Search the catalog by tool ID `review-r-stats`](literature/catalog-20261224-r2/tool-uses.tsv)

[Test paired values or screen a matrix](literature/r-correlation.md) with `r-stats cor`. Use `--group` to separate comparisons and `--screen-id` to compare one feature with every column. The output records the observations used, missing pairs and the test applied.

[Run exact binomial tests in Java](literature/binomial-enrichment.md) for aggregate counts. Check one-sided and two-sided GWAS comparisons, published values and declared testing families.

## Run a first analysis

Save the following tab-separated text as `tests.tsv`. The three hypotheses belong to one correction family.

```tsv
family	id	p
expression	A	0.01
expression	B	0.04
expression	C	0.04
```

```sh
java -jar omicsmatic.jar r-stats p-adjust --input tests.tsv --method BH --out adjusted
```

The `p_adjusted` column of `adjusted/adjusted.tsv` contains 0.03, 0.04 and 0.04 in input order. Each command takes a new output directory. Replace `omicsmatic.jar` with your packaged JAR path and use `java -jar omicsmatic.jar r-stats --help` for the full option list.

To run Fisher’s exact test in R, save this independent example as `counts.tsv`. Columns `a,b,c,d` give the first row and then the second row of a 2 × 2 table.

```tsv
id	a	b	c	d
set1	8	2	3	7
```

```sh
java -jar omicsmatic.jar r-stats fisher-original --input counts.tsv --alternative greater --out exact
```

In `exact/tests.tsv`, this orientation gives a one-sided P value of 0.03489, a conditional odds ratio of 8.153 and a 95% lower confidence bound of 1.155. Reordering the rows or columns can change the direction of the test. [R documentation for Fisher’s exact test](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/fisher.test.html)

## Choose an operation

Inputs are headered TSV or gzip-compressed TSV files. Choose the group, variant, gene, assay or sample unit before constructing the table.

| Command | Required data and scope |
| --- | --- |
| `p-adjust` | Supply `family,id,p` and `--method`. Adjust within each family using BH (alias `fdr`), BY, Bonferroni (`bonferroni`), Holm (`holm`), Hochberg (`hochberg`), Hommel (`hommel`) or `none`. Missing P values keep their positions. |
| `enrich` | Supply `family,id,universe,selected,annotated,overlap`. Tests an inclusive upper hypergeometric tail and applies BH and Bonferroni within each family. Include all terms originally tested. |
| `pool-folds` | Supply `gene,fold,snp,beta,st_err,p_value` and optionally `region`. Supply folds 1–4 with aligned effect alleles. Ranks use the complete list in each fold before intersecting SNPs. Outputs include inverse-variance pooled effects, product and rank statistics, and exclusions. LD pruning is a separate downstream step. |
| `group-summary` | Recompute coefficient tests for disjoint means with an explicit t or normal reference. See [group effects and heatmaps](literature/group-effects.md). |
| `group-anova` | Supply `--response` and `--group`, with optional `--strata` and Gaussian prior `--weight` or `--se` for inverse-variance weights. Add `--effects true` for coefficient and pooled tests, optionally with `--heatmap true`. Compares a common mean with one fitted mean per observed group on the same complete, positive-weight rows. Choose `--test F` (default) or `--test Chisq`. For `Chisq`, supply a positive fixed `--dispersion` or use the fitted residual dispersion. Read `anova.tsv` for tests and degrees of freedom and `groups.tsv` for estimates. |
| `regression-original` | Supply a response and named covariates for a Gaussian linear model or a binomial or quasibinomial logit model. Specify factors, reference levels and missing-value policy. For grouped binomial data, `--response` names successes and `--trials` names totals. Read `coefficients.tsv` and `fitted.tsv`. |
| `fisher-original`, `contingency-original` | Supply `id,a,b,c,d` or complete long tables with `id,row,column,count`, including zero cells. The former runs Fisher’s exact test. The latter runs Pearson’s chi-squared test and returns standardized residuals. Its optional `--adjust-group` repeats each global P value over that table’s cells and adjusts the repeated values within the group. |
| `ivw-original` | Supply `id,fold,beta,se` to pool estimates by inverse-variance weighting. Use `pool-folds` when the four-fold intersection and ranking steps are part of the analysis. |
| `cor-original`, `compare-original` | Test Pearson, Spearman or Kendall correlation. Compare numerical observations using a one-sample, Welch or pooled-variance t test, or a Wilcoxon test. Select pairing, alternative hypothesis, exact calculation or continuity correction where applicable. |
| `matrix-original` | Select named numeric columns for PCA, Euclidean distances, correlations, hierarchical clustering, k-means or factor analysis. Specify scaling, seed, linkage or rotation where applicable. The command also accepts named dissimilarities for clustering and covariance matrices with a sample size for factor analysis. |
| `poly-original`, `spline-original`, `growth-original` | Construct an orthogonal polynomial basis, evaluate a monotone Hermite spline at supplied coordinates, or fit a logistic replication-timing curve to one prepared bin. Supply the measured points and any endpoint anchors used in the intended fit. |

## Match the paper’s analysis

- **Driver burden and genetic ancestry.** R012 used covariate-adjusted linear regression within cohorts and reported stats 4.4.1. Supply each cohort’s burdens, continuous ancestry proportion and measured covariates to `regression-original`. The study used additional software for its gene-level logistic tests and pooled meta-analysis. [R012 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597819/)
- **Primary versus metastatic tumors.** R018’s paper names Fisher’s exact test. Its released enrichment script uses Pearson’s chi-squared test, extracts standardized residuals and applies BH to repeated cell-level P values within tumor type. To follow the script, use `contingency-original --adjust-group tumor_type`. Its binomial-model script combines profile-likelihood odds-ratio intervals with Wald P values. The paper reports R 4.3.2 and stats 4.3.3. [R018 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447112/) · [Authors’ analysis scripts](https://zenodo.org/records/20038793)
- **Brain cis-eQTL pooling and enrichment.** R015 identified stats 3.6.2 for pooling four training-fold estimates. Its enrichment analysis used region-specific gene backgrounds. Supply the full fold tables to `pool-folds` and the complete per-region counts to `enrich`. The original brain training-fold tables and complete regional memberships were unavailable for the project’s historical comparison. [R015 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) · [Authors’ fold-pooling code](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/cisEQTL_helper_functions.R#L300-L357)
- **Mechanistic clusters in type 2 diabetes.** R033 compared index-variant association z scores (effect estimate divided by its standard error) across clusters, separately for each axis of genetic variation. The Methods specify identity-link models and ANOVA. They leave the test statistic and dispersion choice unspecified. Record those choices when using `group-anova`. See [group effects](literature/group-effects.md) for the separate trait-by-cluster heatmap and inverse-variance models. The polygenic-score analyses require different inputs. [R033 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/)
- **Age-dependent expression.** P021 used `stats::poly` for the orthogonal basis of transformed age. `poly-original` covers that step. The authors used `dream` for mixed-model fitting and model selection. [P021 Methods](https://doi.org/10.1038/s41586-026-10271-7)

A synthetic R check compares the grouped model using explicit test choices. [Grouped ANOVA comparison script](literature/r-stats/check_group_anova.R)

## Compare variant clusters

For a table with columns `axis`, `cluster` and `z`, the following command fits both models separately for each axis. The response is the signed effect estimate divided by its standard error. The example selects a chi-square test with estimated residual dispersion. To use the Gaussian F test, set `--test F`.

```sh
java -jar omicsmatic.jar r-stats group-anova --input variants.tsv --response z --group cluster --strata axis --test Chisq --out cluster-results
```

## Runtime and warnings

| Status | What to do |
| --- | --- |
| **SKIP3, exit 3** | Read `WARNINGS.md` or the terminal diagnostic. For original commands, install or select an accessible `Rscript` and the requested stats edition, then retry in a new directory. Use `--rscript PATH` and, when matching a particular analysis, `--expected-version VERSION`. |
| **FAIL2, exit 2** | Check the named input and options. Common causes include missing columns, incompatible counts, an incomplete contingency table, and a model that cannot be fitted. Correct the issue and choose a fresh output directory. |
| **Completed with warnings** | Read the recorded warnings before interpreting numerical results, particularly for ties, poorly identified coefficients or nonconverged fits. |

The regression, contingency, Fisher and IVW worker also needs `jsonlite`. Binomial profile intervals on R releases before 4.4 require `MASS`. The vector, matrix and curve worker uses base R. Historical checks exercised stats 4.3.3 and 3.6.2 on selected operations. A reported edition elsewhere in the catalog identifies a study environment and may require a separate installation.
