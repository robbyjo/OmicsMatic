# Compare fitted models and published summaries

`model-compare` runs in Java with supplied numerical tables. It implements selected operations from pROC, fmsb, cocor and boot. No R installation is needed for these commands. Supply the scores, outcomes, fitted deviances and any group membership yourself. The command does not train prediction models or determine relatedness.

**Read the terminal and check `analysis-status.json` before using any results.** For **SKIP3**, restore the missing file or leave the comparison skipped. For **FAIL2**, correct the named option, column, value or design and rerun in a fresh output directory. On success, read any `WARNINGS.md` and check the row counts, exclusions and assumptions. A failed or skipped calculation publishes no result tables.

Use tab-separated text with one header row. Use distinct IDs or model names and finite numbers. All examples use `omicsmatic.jar` as a placeholder for the actual package name. Each command needs `--input FILE --out NEW`.

## Compare ROC curves on the same people

Save this as `scores.tsv`.

```tsv
id	outcome	baseline	new
a	0	1	0
b	0	2	1
c	0	3	2
d	1	1	1
e	1	3	2
f	1	4	3
```

```sh
java -jar omicsmatic.jar model-compare roc --scores baseline,new --input scores.tsv --out test-roc
```

The two AUCs are 0.666667 and 0.777778. Their paired difference is 0.111111 (SE 0.124226, two-sided P 0.371093). The paired test compares each later score with the first. Use `--compare previous` to compare adjacent scores. Give one column to obtain a single ROC curve.

* `--subset all` is the default. For `evaluation`, supply `split` with values `training` or `evaluation`. For `unrelated`, supply `unrelated` as 0 or 1. Combine the restrictions with `evaluation-unrelated`. Use an independently chosen evaluation set. An `NA` outcome or selected score excludes that row from **every** curve. Inspect `exclusions.tsv`.
* `--direction higher` predicts a case for a score at least as large as the threshold. `lower` reverses that rule. `auto` uses the observed medians for each score, choosing higher on equality. Prefer prespecified directions on held-out data. Check warnings if directions differ.
* `curve.tsv` lists threshold, sensitivity and specificity. A tied case and control share half credit. `auc.tsv` gives DeLong SEs and 95% normal intervals clipped to [0,1]. `paired.tsv` uses within-person differences of DeLong placements for the SE and an unclipped interval. With one member of either class, these uncertainty estimates are unavailable. Identical predictions give a paired z of 0 and P of 1. A zero SE with a nonzero difference gives infinite z and P of 0. Examine perfect separation before drawing conclusions.

[P090](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/) specified a 70/30 generation and evaluation split. [P128](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553296/) restricted AUC estimation to unrelated people. Their individual evaluation sets were unavailable here. The [released P128 code](https://github.com/nkurniansyah/Alzheimer_PRS/blob/588cf099df008eb80872dea40a04a477a06510a2/Code/auc.R#L13-L52) shows a separate sampling step. Provide explicit flags for the design being checked.

### When only published AUCs are available

Use `reported --compare previous` on ordered columns `model n auc published_delta`. The last column is optional. Use `NA` for a missing delta. The output includes the computed change and the residual after subtracting the published change. Equal sample sizes do not establish paired membership. Rounded AUCs are insufficient for a paired test.

For [P120](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/), the four AUCs in [ST20](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695664.1/41588_2025_2410_MOESM4_ESM.xlsx) increase from 0.634 to 0.833, 0.849 and 0.859. The three changes of 0.199, 0.016 and 0.010 agree at printed precision. **ST20 gives 5,252 observations per model. The article describes 5,452 at baseline.** The reason for the difference is unresolved. No individual-level P values were regenerated.

## Fitted summaries

| Mode | Required columns | Interpretation |
| --- | --- | --- |
| `nagelkerke` | `model n null_deviance deviance` | Both models must use the same rows. Supply positive null deviance and nonnegative fitted deviance. P090 used age, age squared, sex and ten PCs in the null. An intercept-only null answers a different question. |
| `cocor` | `id r1 n1 r2 n2` | Independent groups only. Both sample sizes must exceed 3 and correlations must be strictly inside (−1,1). Choose `--alternative two-sided` (default), `greater` or `less` for the first correlation versus the second. |

`results.tsv` gives Nagelkerke R² from the ratio of `expm1((deviance-null_deviance)/n)` to `expm1(-null_deviance/n)`. Negative values flag poorer fits. For correlations it reports the first minus the second, the standardized Fisher transformation difference, its normal tail probability and a two-sided 95% Zou interval. Direct small-tail evaluation can preserve tiny probabilities that round to zero when subtracted from one.

* [P168](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447103/) names cocor. In [ST15](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx), 3,191 of 3,345 comparisons agreed with the two-sided Fisher calculation to within 5.4 × 10⁻¹⁴ absolute error, including 15 reported zeros. The verifier records the 154 incomplete or boundary comparisons separately. The agreement supports this choice of test without establishing the authors’ exact call.
* [P244](https://doi.org/10.1016/j.ajhg.2025.07.003) uses a [greater alternative](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/figure_scripts/fig_3_overlap_and_bar.R#L181-L221). The released numeric exports give P = 5.82368 × 10⁻⁷ for U, consistent with 5.8 × 10⁻⁷ in print. V gives P = 0.0114473 without a corresponding printed P value. Counts include flattened, padded matrix entries. The authors caution that the estimates are partly dependent. Treat these as arithmetic checks.

## Resample aligned observations

Supply a positive integer `--seed` and optionally `--draws` (default 10,000). Each method draws independent rows with replacement, keeping each row’s values together. Sampling uses R’s Mersenne Twister and rejection sampling in the column order of the ordinary boot index matrix. Do not use row sampling for family clusters or repeated observations. Input limits are 2 to 1,000,000 draws, 25 million resampled rows and 5 million selected numerical cells.

```sh
java -jar omicsmatic.jar model-compare bootstrap --input paired.tsv --seed 123 --out fixed
java -jar omicsmatic.jar model-compare partial --input continuous.tsv --covariates age,age2 --seed 123 --out refit
java -jar omicsmatic.jar model-compare residual --input contrast.tsv --draws 100000 --seed 123 --out residuals
```

* **bootstrap** uses `id y first` and optional `second`. It reports Pearson r, r² and, if a second predictor is supplied, first minus second for both measures.
* **partial** uses `id y score` and any listed numeric covariates. An intercept is implicit. Each draw refits reduced and full least-squares models and reports one minus the full-to-reduced ratio of residual sums of squares. The adjusted statistic first divides each sum by its residual degrees of freedom. It may be negative. For [P076](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/) use 10,000 draws and the adjusted statistic’s normal limits, following the [BioMe script](https://github.com/clivehoggart/BridgePRS_data/blob/a21b660fe64cbc6d12a92cf460dee34efd2fb8bf/biome_scripts/biome_var_explained.R). Supply a full-rank design with at least three more rows than covariates.
* **residual** uses `id y x covariate`. It compares the residual of x after regression on the covariate to the original x. For Δr it resamples fixed residuals. For Δr² it refits the residual model inside every draw. This follows the two different statistics in [P117](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553300/) and [the archived script](https://zenodo.org/records/20258071) (`Cholesterol_proliferation.Rmd`, lines 165–229). Java shares draws between the statistics. The article code makes separate calls with 100,000 draws. Matching the seed alone will not reproduce its entire stream.

Check `results.tsv` for the estimate, valid draw count, bias, sample SE, bias-corrected normal limits and percentile limits using normal-quantile interpolation. Undefined draws are omitted and counted. Fewer than two valid draws stop the analysis. The fraction at or below zero is supplied only for differences when all draws are valid. This is the descriptive fraction used by the P117 script. Do not interpret it as a general null test.

## Reproduce the checks

The [R reference](model-compare/reference.R) uses [pROC](https://rdrr.io/cran/pROC/man/roc.test.html) 1.19.1, [fmsb](https://rdrr.io/cran/fmsb/src/R/fmsb.R) 0.7.8, [cocor](https://rdrr.io/cran/cocor/man/cocor.indep.groups.html) 1.1.4 and [boot](https://stat.ethz.ch/R-manual/R-devel/library/boot/html/boot.ci.html) 1.3-32 on R 4.6.1. These are validation versions. See the catalog for each paper’s reported release. Across 291 numerical comparisons on synthetic data, the maximum absolute difference was below 2 × 10⁻¹⁴. Private cohorts were not reanalyzed.

For [verification](model-compare/verify.py), use Python 3.14 with NumPy, SciPy and openpyxl. Save the linked ST20 and ST15 workbooks under `sources` as `P120.xlsx` and `P168.xlsx`. The [P244 check](model-compare/p244.py) reads 12 files over HTTPS or from `sources/P244` with repository-relative paths. All external inputs are checksum-checked. If comparison dependencies or files are unavailable, skip verification until you can supply them.

```sh
python docs/literature/model-compare/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --source sources --out verification.json
```
