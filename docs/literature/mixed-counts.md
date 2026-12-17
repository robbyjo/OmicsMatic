# Mixed models for counts and proportions

Use `mixed-counts fit` with a complete numerical table. The Java command validates the design, runs the bundled R worker and checks the resulting model tables before publishing them. `mixed-counts correlate` runs in Java on previously paired probabilities.

**Check the exit code before using any results.**

* **SKIP3** means an input or required runtime is unavailable. Restore the named file or set `--rscript` to an accessible Rscript executable. Install missing packages in that R library only where permitted. If installation is unavailable, leave the analysis skipped.
* **FAIL2** means an input, option, fitted model or output check failed. Read the error and `WARNINGS.md`. Check missing values, rank, category coding, model convergence, the Hessian and the number of levels. Inspect timeouts before increasing `--timeout` (seconds, default 900). Correct the problem and rerun in a fresh directory.
* `analysis-status.json` and `manifest.yaml` record the outcome. A failure or skip publishes no statistical tables. A successful fit can still carry warnings. Review near-zero random effects and any package messages before drawing conclusions.

## Install and run

The fit requires R with [glmmTMB](https://glmmtmb.github.io/glmmTMB/reference/glmmTMB.html) and jsonlite. [emmeans](https://rvlenth.github.io/emmeans/articles/interactions.html) supplies marginal comparisons. [DHARMa](https://cran.r-project.org/package=DHARMa) supplies simulated residuals. Its `simulateResiduals` function must support `simulateREs`. If allowed, run the following in the R installation you intend to use.

```r
install.packages(c("glmmTMB","jsonlite","emmeans","DHARMa"), repos="https://cloud.r-project.org")
```

Replace `omicsmatic.jar` with your JAR path. Include an explicit `--rscript` path if Rscript is outside PATH. The examples use anonymized column names.

```sh
java -jar omicsmatic.jar mixed-counts fit --input counts.tsv --family compois --response value --terms group,time,group:time --factors group,time --random subject --test group:time --report reduced --emmeans group,time --out count-fit
java -jar omicsmatic.jar mixed-counts fit --input proportions.tsv --family beta --response percent --terms Segment,Group,Segment:Group --factors Segment,Group --random Mouse --coding sum --emmeans Segment,Group --stratify true --pool true --adjust sidak --diagnostics true --out proportion-fit
java -jar omicsmatic.jar mixed-counts fit --input example.tsv --family nbinom2 --response count --terms x,w,u,x:w,x:u --test x:w,x:u --random block,person --offset off --out joint-fit
java -jar omicsmatic.jar mixed-counts correlate --input paired.tsv --out correlations
```

## Model specification

Use a UTF-8 tab-separated table with one unique `id` per observation. Repeated observations may share an explicit grouping key. Choose separate names for the response, predictors, group identifiers and offset. Use simple column names beginning with a letter, followed by letters, digits or underscores. Input values must be complete. The command does not impute observations or recode boundary values.

| Option | Interpretation |
| --- | --- |
| `--family compois` | Mean-parameterized Conway–Maxwell–Poisson counts with a log link. |
| `--family nbinom1` or `nbinom2` | Nonnegative integer counts, log link. Variance is μ(1 + φ) or μ + μ²/φ, respectively. See [family definitions](https://glmmtmb.github.io/glmmTMB/reference/nbinom2.html). |
| `--family beta` | Continuous response strictly between 0 and 1, with a logit link. Use fractions. |
| `--terms` | Comma-separated fixed terms. Include the main effects for interactions. A colon joins variables in interactions of order two or three. All fits include an intercept. |
| `--factors` | List categorical predictors. Other predictors are numeric. Level order follows first appearance. The default coding is treatment with the first level as reference. `--coding sum` selects sum contrasts. |
| `--random` | One random intercept per grouping column. Provide observed identifiers, including any nesting needed to make identifiers unique. This is optional. |
| `--offset` | One numeric offset already expressed on the link scale. There is no automatic logarithm. |
| `--test` | Fixed terms removed together from the full model for a nested likelihood-ratio test. Specify the reduced model explicitly through this list. Both fits use the same observations, random structure and family. |
| `--report` | Select full (default) or reduced for predictions, margins and diagnostics. Reduced requires a test. There is no automatic model selection. |
| `--emmeans` | List categorical predictors for equal-weight marginal means and pairwise contrasts on the link scale. Check interactions before averaging. The default adjustment is Tukey. Sidak, Holm, Bonferroni and none are also available. |
| `--stratify true` | Specify exactly two margin factors. Compare each within levels of the other. Adjustment applies separately within each stratum. Add `--pool true` to adjust jointly across strata, still separately for each direction. Pooled Tukey is unavailable. |
| `--diagnostics true` | Request DHARMa probability integral transform residuals and uniformity and dispersion tests without refitting. Defaults are conditional simulation, 250 draws and seed 123. Use `--simulate unconditional` to simulate random effects again. |

The fit writes `models.tsv`, `coefficients.tsv`, `fitted.tsv` and `versions.tsv`. Depending on the design and requested options, it also writes `random.tsv`, `lrt.tsv`, `means.tsv`, `pairs.tsv`, `residuals.tsv` and `diagnostics.tsv`. The worker fits by maximum likelihood. Java cross-checks the likelihood-ratio statistic, degrees of freedom and asymptotic chi-square probability. This interface covers fixed-term tests. It does not test random-effect variances on a boundary.

Use `correlate` for a table with `id`, `reference_p`, `alternative_p` and optional `stratum`. Select observations and align the two analyses by identifier before submitting complete pairs. The command writes Pearson correlations and two-sided tests to `correlation.tsv`. Check that observations are independent and both series vary. Selection changes the distribution. A high correlation alone cannot establish calibration or agreement.

## What the papers support

### P005 · count models

The [article](https://doi.org/10.1038/s41586-025-09887-y) reports a log-link COM-Poisson fit, interaction test and marginal comparisons. The [Figure 2 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823418.1/41586_2025_9887_MOESM6_ESM.xlsx) supplies the numeric observations and model output on sheet `2m - WDM timecourse`. We fit a group-by-time interaction against the additive model, keeping the same subject intercept in both. The reported estimates and Tukey comparisons use the additive fit.

| Block starting row | Observations | Subjects | Recalculated χ² (2 df) | Recalculated p | Printed p |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 225 | 27 | 3.77924 | 0.15113 | 0.1511 |
| 21 | 171 | 29 | 2.59297 | 0.27349 | 0.2735 |
| 40 | 170 | 28 | 2.77442 | 0.24977 | 0.2498 |

**Grouping assumption.** Four identifiers recur across conditions in the third block. Treating the condition and identifier together as a key reproduces the printed model size and test. Treating each identifier literally gives 24 subjects and p = 0.24537. The verifier retains both. The printed results alone cannot establish the true matching.

### P018 · proportional responses

The [article](https://doi.org/10.1038/s41586-025-09770-w) describes two-way ANOVA and Tukey comparisons in Extended Data figure legends 6j and 9k. The [analysis scripts](https://zenodo.org/records/17156454) and [Supplementary Table 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM9_ESM.xlsx) support a beta mixed model and Sidak comparisons. We followed the latter. See lines 425–472 of `Code_Juvenile.Rmd` and 490–537 of `Code_Adult_updated.Rmd`. We used a logit link, sum coding, both categorical effects, their interaction and a subject intercept. Each factor has 24 pairwise tests pooled across strata. The scripts leave DHARMa simulation settings at package defaults. We fixed the simulation method, count and seed to make the numerical check reproducible.

Individual identifiers are missing from the [juvenile](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM11_ESM.xlsx) and [adult](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM12_ESM.xlsx) worksheets. We assumed that the same position within each of four category blocks identifies the same subject in a group. Each reconstructed profile sums to one within 10⁻⁹. That check cannot establish subject identity. Review the near-zero random-intercept standard deviations in both fits. The model treats the four proportions separately despite the sum constraint.

**Discrepancy in the juvenile worksheet.** Of 48 Sidak-adjusted comparisons, 22 matched the printed p-values or bounds. Comparison 37 in verifier order changed from 0.0514 to 0.02586 and comparison 40 from 0.0660 to 0.03722. These are the two changes in significance at 0.05. The largest absolute differences in estimate, standard error and adjusted p were 0.4494, 0.0276 and 0.7668. Do not treat these comparisons as reproduced. Confirm original subject matching and analysis inputs before interpreting the differences. The adult worksheet agreed on all 48 adjusted p-values at printed precision, with estimate and standard-error differences below 5 × 10⁻⁸. The verifier treats `<.0001` as an inequality.

### P170 · count-model sensitivity

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597823/#Sec25) describes a negative binomial alternative and Pearson comparison of paired test probabilities after selection. The text refers to Equation 1, although the count model is shown in Equation 2. The [released example](https://github.com/immunogenomics/reQTL/blob/bb5d5fa584bceae9ddef895c57682bf2adb48b79/IAV/screQTL/sceQTL_Randolph_IAV_glmm_reQTL_2df_model.R#L149-L155) specifies a Poisson model. We could not establish which negative binomial variance function was used. Controlled numerical examples cover both alternatives with an offset and a joint two-term test. Another example checks the paired Pearson calculation against R. No P170 study fit or selection is claimed.

## Independent numerical check

Use Python 3.11 or newer with [the workbook dependency](mixed-counts/requirements.txt) and the R packages above. Restore the five files listed in `sources()` in [verify.py](mixed-counts/verify.py) under `workbooks/` using the pinned URLs and filenames. Save the unmodified Zenodo archive as `P018.zip`. The verifier checks SHA-256 before use. Review [reference.R](mixed-counts/reference.R) for the direct package calls. The verifier uses a new output file.

```sh
python docs/literature/mixed-counts/verify.py --source workbooks --jar omicsmatic.jar --out comparison.json
```

The Windows check used R 4.6.1, glmmTMB 1.1.15.2, TMB 1.9.27, DHARMa 0.5.1, emmeans 2.0.5 and jsonlite 2.0.0. R reported locale warnings and packages built under R 4.6.2. The Java command and the direct R calls agreed across 2,923 numeric values in 49 tables. The maximum absolute difference divided by the larger of one and the reference magnitude was below 3 × 10⁻¹⁶. This checks the implementation with the stated assumptions. Differences from the published worksheets are recorded separately.
