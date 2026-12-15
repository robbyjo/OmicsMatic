# Study statistics on tabular data

Run `java -jar omicsmatic.jar study-stats` with the operation and arguments below. Replace the jar name with the path to your build. Each command reads a tab-separated file with a header and writes to a new directory. Use finite numeric values, explicitly code indicators and align directions before combining estimates. These are specific methods from the papers, with the scope and validation below. See [the paper crosswalk](PUBLIC-STUDY-USES.md), [the R007 figure](R007.md) and [the R006 consensus check](ENFUSION.md).

## Examples

```sh
java -jar omicsmatic.jar study-stats ranknorm --input residuals.tsv --values residual --by tissue,dataset --out rn
java -jar omicsmatic.jar study-stats sumz --input tests.tsv --p upper_p --sample-size n --by gene,tissue --out combined
java -jar omicsmatic.jar study-stats pcor --input traits.tsv --values score,ancestry,age --method spearman --out correlations
java -jar omicsmatic.jar study-stats simplem --input correlation.tsv --quant 0.995 --out effective
java -jar omicsmatic.jar study-stats ptdt --input trios.tsv --child child --mother mother --father father --by diagnosis --out trios
java -jar omicsmatic.jar study-stats ptdt-summary --input published.tsv --mean mean --se se --n n --out summaries
java -jar omicsmatic.jar study-stats auc-se --input auc.tsv --auc auc --positive cases --negative controls --out uncertainty
java -jar omicsmatic.jar study-stats compare --input validation.tsv --outcome trait --adjust age,sex --add score --family gaussian --out nested
java -jar omicsmatic.jar study-stats fisher --input counts.tsv --counts a,b,c,d --out exact
```

| Paper | Calculation | Interpretation |
|---|---|---|
| R015 | RNOmni RankNorm and metap sumz | Rank within each stratum using average ties and offset 0.375 by default. For independent upper-tail probabilities, weight each normal score by the square root of sample size and divide their weighted sum by the Euclidean norm of the weights. A two-sided P value alone loses direction. |
| R023 | ppcor | Each pair is adjusted for every other named column. Pearson, Spearman and Kendall use their corresponding correlation matrices. Inspect warnings before interpreting singular cases. |
| R036 | hscovar simpleM | Use the eigenvalues of a labeled correlation matrix, with row IDs in the first column. The effective count depends on the variance threshold. The paper’s count of 48 is not a default. |
| R022 and R039 | Polygenic transmission disequilibrium | Scale the difference between a child and the midparent mean by the sample standard deviation of midparent scores within group. Test the mean against zero using a two-sided one-sample t test. Published summaries bypass the scaling step. |
| R037 | auctestr, rsq and lmtest | Compute Hanley–McNeil standard errors from case and control counts, Gaussian partial and adjusted partial R², and likelihood ratios for nested Gaussian or binomial models. This scope excludes arbitrary R formulas and mixed models. |
| R006 | Fisher exact test | Enter four integer counts in row order for each 2 × 2 comparison. The authors name three statistical environments collectively. The exact package used for each test is unspecified. |

## Independent checks

Run the following from the repository root with Python 3, Java 21, R with MASS, and an unused output directory. The first script verifies seven [pinned sources](../../../tools/literature/statistical_workflows/study_stats_sources.json) before reading named functions. Use `--source DIR` to supply the same files offline. The second uses the original supplementary workbooks listed in [the public source manifest](TABLE-SOURCES.json) with Python openpyxl and SciPy installed.

```sh
python tools/literature/statistical_workflows/verify_study_stats.py --jar omicsmatic.jar --out comparisons
python tools/literature/statistical_workflows/check_public_tables.py --jar omicsmatic.jar --tables tables --out public-check
```

Both packaged builds agreed on all 13 numerical checks against R 4.6.1. The largest absolute discrepancy was 5.69 × 10⁻¹⁴ or less. The comparison uses RNOmni 1.0.1.2, metap 1.12, ppcor 1.1, hscovar 0.4.2, auctestr 1.0.0, rsq 2.7 and lmtest 0.9-40, plus base R tests. These seeded numerical controls establish method behavior. Only the comparisons below, the separate consensus and figure checks, and the [upstream report](UPSTREAM.md) use measured publication data.

- **R006** All 27 Fisher comparisons in Supplementary Tables 10, 11 and 13 agreed at the displayed precision or threshold. Relapse comparisons use remission counts as denominators.
- **R037** Joined case and control counts from Table S1 to Tables S9–S14 by Phecode. All 4,107 AUC standard errors agreed within 10⁻¹⁰. The largest difference was 6.94 × 10⁻¹⁷.
- **R022** Table S9 has 20 pooled estimates. The largest absolute differences from rounded summaries were 0.000154 for P values and 0.0000354 for confidence bounds.

**Warning about R022** In rows 23–32 the printed standard-error column includes negative values. Interpreting the three fields as lower bound, upper bound and standard error gives a maximum P-value difference of 2.55 × 10⁻⁷ and a maximum bound difference of 0.0000326. The checker reports these ten results separately. Verify the column order with the authors before relying on those sex-stratified results.

**When a run is skipped or fails** A missing dependency or file can cause SKIP3. Supply the requested path or install the named package in a permitted environment and retry. FAIL2 signals a failed run or invalid input. Check column names, denominators, grouping, variation, model rank and the reported diagnostic. Use a fresh directory after correcting the issue. Read `WARNINGS.md` before interpreting any results. Do not use a partial directory as a successful analysis.
