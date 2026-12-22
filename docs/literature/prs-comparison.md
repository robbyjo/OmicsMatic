# Compare polygenic scores on matched traits

Use `prs-validation compare` when you have validation estimates from several score models on the same traits. The Java command ranks scores within each trait and compares models across traits. For participant-level predictions, use [prs-validation evaluate](prs-validation.md).

**Check comparability first.** Each panel should use the same validation population, trait definitions, covariates and measurement scale across models. Give different studies and adjustment sets different panel names. Include the outcome type in the panel if scales differ. Correlated traits can invalidate the nominal paired t test. Interpret all P values as unadjusted.

## Try it

Save this tab-separated example as `scores.tsv`. Keep IDs as strings, including leading zeros.

```tsv
panel	metric	trait	model	estimate
heldout	auc	001	base	0.54
heldout	auc	001	new	0.57
heldout	auc	002	base	0.61
heldout	auc	002	new	0.60
heldout	auc	003	base	0.58
heldout	auc	003	new	0.58
heldout	auc	004	base	0.59
heldout	auc	004	new	NA
```

```sh
java -jar omicsmatic.jar prs-validation compare --input scores.tsv --models base,new --out result
```

The alternative wins once, loses once and ties once. The mean change in AUC is +0.006667 across the three complete traits. Both models have rank 1.5 for trait 003. Replace the missing estimate for 004 before including that trait. Run again with a new output directory.

Supply at least two distinct model names in comparison order. Use one row per panel, metric, trait and model. Use `auc`, `r2` or `partial_r2` as fractions from 0 through 1. Do not include unrequested models. The command groups by panel and metric. If a requested model row or estimate is missing, **every comparison in that group drops that trait**. Use separate invocations for different sets of models with different trait coverage.

| Output | What to check |
| --- | --- |
| `ranks.tsv` | Higher estimates rank first. Ties receive the average rank. Every co-leader has `leader=true`. Inspect MISSING_MODEL, MISSING_ESTIMATE and INCOMPLETE_TRAIT before proceeding. |
| `models.tsv` | Compare complete and skipped counts, means, medians, mean ranks, sole wins, shared wins and the count of AUC values strictly above 0.55. |
| `pairs.tsv` | For every earlier and later model in the supplied order, change equals later minus earlier. Wins favor the later model. The two-sided paired t test and 95% interval describe mean change across traits. |
| `WARNINGS.md`, `analysis-status.json`, `manifest.yaml` | Review skipped rows and tests even on success. Restore unavailable inputs after SKIP3. Correct invalid records or options after FAIL2. Always retry in a fresh directory. |

The mean of individual ratios (`mean_ratio`) omits zero baselines. Check `ratio_n`. The ratio of means (`ratio_of_means`) uses all complete traits and is unavailable if the baseline mean is zero. The test is skipped if fewer than two complete traits remain or their differences have effectively zero variation. Descriptive results remain available where defined.

## Taiwan Precision Medicine Initiative · R037

The [Nature study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) evaluated scores on 20,000 held-out people. The verifier checks published performance estimates from [Tables S9–S14](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx). It requires no individual records and fits no score weights.

Run from the repository root with Python 3.10+, Java 17+, base R and access to the public workbook. Use the path to your built JAR.

```sh
python -B tools/literature/prs-validation/compare.py --jar build/cli/omicsmatic-0.4.1.jar --out tpmi
```

The [extractor](../../tools/literature/prs-validation/tpmi.py) checks the workbook size, SHA-256, sheet titles, columns, exact trait codes and names. It writes `single.tsv` and `mix.tsv`. The [verifier](../../tools/literature/prs-validation/compare.py) runs both comparisons, checks 8,714 ranks, 61 model summaries and 98 pairs against [base R](../../tools/literature/prs-validation/compare.R), then writes `comparison.json` with hashes and study checks. If a prerequisite is unavailable, install or configure it before retrying. Select executables with `--java` and `--rscript`.

### Five individual methods

Tables S9–S13 provide three settings per method, covering PRS alone, adjustment for sex, age and array, and additional PC adjustment. The extractor reads AUC from C/E/G and R² from I/K/M, shifted one column right for S11 because of phi. The adjusted estimates include covariates. The 8,310 records form nine panel and metric combinations. In the PRS-only setting the leaders were as follows.

| Model | Highest AUC among 265 binary traits | Highest R² among 24 quantitative traits |
| --- | ---: | ---: |
| LDpred2 | 139 | 10 |
| Lassosum2 | 29 | 1 |
| PRS-CS | 47 | 13 |
| SBayesR | 33 | 0 |
| MegaPRS | 17 | 0 |

The ranking includes all traits. Separately, LDpred2 AUC exceeded 0.55 for 105 binary traits. All 105 had companion **R²** P below 0.05. Those P values cannot establish AUC significance. Keep entries printed as `<1E-300` as bounds. S12–S14 reverse the first two partial R² headers relative to S9–S11, so the verifier excludes partial R².

### PRSmix+ versus LDpred2

Match S14 columns B/C to S9 A/B. Compare PRS-only R² from S14 J against S9 I and binary AUC from S14 D against S9 C. Each trait occurs in its own group and again in `All` for the study-wide comparison. **Never sum the groups and All together.**

| Group | Binary + quantitative | Mean AUC for LDpred2 → PRSmix+ | Mean of individual R² ratios |
| --- | ---: | ---: | ---: |
| Cardiometabolic | 17 + 10 | 0.607930 → 0.648233 | 1.770140 |
| Autoimmune | 17 + 0 | 0.641386 → 0.659211 | 1.351046 |
| Kidney-related | 10 + 3 | 0.600934 → 0.610288 | 1.349598 |

**The paper prints 1.349 for the kidney group.** The individual ratios average 1.349598028, which rounds to 1.350 at three decimal places. The report retains this discrepancy.

Across 57 traits, PRSmix+ had higher R² for 54 and lower R² for 696.42, 594 and 790.6. AUC increased for 40 of 44 binary traits. The mean R² difference of +0.01119096 yields t = 9.767465 with 56 degrees of freedom and two-sided P = 1.06505 × 10⁻¹³, matching the reported 1.07 × 10⁻¹³. This pooled comparison reproduces the paper's analysis across correlated outcomes with different R² scales. Interpret the result within that study.
