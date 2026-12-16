# Longitudinal growth and trajectory mediation

Use `growth-models` to fit individual trajectories and a separate model of how a measured or assigned trajectory relates to an outcome. [Zhang et al. (Nature, 2025)](https://doi.org/10.1038/s41586-025-09542-6) used these approaches for repeated questionnaire scores and age at diagnosis. These commands require user-supplied observations. Keep identifiers and individual probabilities private.

**Check `analysis-status.json` and `WARNINGS.md` before interpretation.** A **SKIP3** means an input, executable or exact R package is unavailable. Restore the input or install the indicated package and dependencies if permitted. Otherwise leave the analysis skipped. For **FAIL2**, inspect the diagnostic, correct the input, model or convergence issue and retry in a new folder. A successful fit may still report warnings, including failed starts. Read `runtime.log` for R diagnostics after a successful run.

## R packages

Supply an absolute path to Rscript. The runner uses `--vanilla`. Choose an isolated R library with `R_LIBS_USER` before starting Java. If the environment allows installation, use a compatible R toolchain and install the approved versions in that library. For example, in R with the target library first in `.libPaths()`, run the following.

```r
install.packages("remotes", repos="https://cloud.r-project.org")
remotes::install_version("lavaan", version="0.6-19", repos="https://cloud.r-project.org", upgrade="never")
remotes::install_version("lcmm", version="2.1.0", repos="https://cloud.r-project.org", upgrade="never")
```

The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) specifies lcmm 2.1.0 in Methods and 2.2.1 in Code availability. The adapter defaults to Methods. To check the other release, install lcmm 2.2.1 in a separate library, select that library and pass `--lcmm 2.2.1`. Both releases were tested. No automatic release substitution occurs.

## Linear trajectories

Use a tab-separated table with unique `id` first and at least three numeric visit columns in chronological order. Each column corresponds to one element of `--times`. Use increasing time scores in meaningful units and use zero for the visit at which the intercept is desired. For example, these times represent measurements at ages 3, 5, 7, 10 and 14. Use `NA` for unobserved visits. Supply at least one measurement per subject and two per visit.

```sh
java -jar omicsmatic.jar growth-models growth --input visits.tsv --times 0,2,4,7,11 --rscript /path/to/Rscript --out one-stratum
java -jar omicsmatic.jar growth-models mixture --input visits.tsv --times 0,2,4,7,11 --max-classes 4 --starts 10 --seed 123 --rscript /path/to/Rscript --out groups
```

- **Growth** fits [lavaan growth](https://lavaan.ugent.be/tutorial/growth.html) with a latent intercept and linear slope, free covariance, separate residual variances and full-information maximum likelihood. Fit each prespecified stratum separately. `results.tsv` reports latent means and `fit.tsv` reports likelihood, BIC and the model chi-square statistic with its degrees of freedom.
- **Mixture** fits one through four classes using [lcmm hlme](https://cecileproust-lima.github.io/lcmm/reference/hlme.html) on the observed visits. The chosen specification uses a random intercept with class-specific scale, class-specific intercepts and slopes, intercept-only class membership and a common residual variance. These are explicit modeling choices. The publication does not pin every variance or starting-value setting. Each multiclass fit starts from the single-class model, then tries random initializations. Only full convergence counts. The highest finite log likelihood among converged starts for each class count enters the comparison. Review `starts.tsv` for the optimizer code at every start. A code of −1 indicates an R error. No mixture comparison is admitted without a converged single-class fit and at least one converged multiclass fit.
- `results.tsv` reports sample-size-adjusted BIC, BIC, normalized entropy and the size of the smallest class by maximum posterior assignment. The lowest BIC flag excludes models with any class below 5%. Compare entropy and substantive plausibility before choosing. `curves.tsv` contains the mean intercept and slope per class. `posterior.tsv` contains every subject's probabilities and assigned class for every fitted class count, including models excluded from ranking. Class numbers are arbitrary. Match by trajectory shape across fits.

## Mediation

```sh
java -jar omicsmatic.jar growth-models mediation --input paths.tsv --bootstrap 5000 --seed 123 --rscript /path/to/Rscript --out paths
```

Supply complete `id`, `outcome`, `exposure`, `mediator` columns in that order followed by optional numeric covariates. For binary membership, align assignments by ID from one reviewed fit. Explicitly encode which class is 1 and which is 0. Do not treat unordered multiclass labels as a numeric scale.

The [lavaan path model](https://lavaan.ugent.be/tutorial/mediation.html) adjusts both linear equations for the same covariates. It estimates exposure to mediator (`a`), mediator to outcome (`b`), direct, indirect (`a*b`) and total effects. `results.tsv` includes raw estimates and fully standardized point estimates. Standard errors come from an ordinary case bootstrap. Intervals are the 95% percentile limits on the raw scale. P values use lavaan's two-sided normal reference with the bootstrap standard error. Failed or inadmissible draws invalidate the run. The [supplementary note 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12571882.1/41586_2025_9542_MOESM1_ESM.docx) gives 5,000 resamples but leaves some inferential choices unspecified. This model treats class assignments as observed and cannot establish causality. Fit single-mediator paths separately when appropriate.

## Checks and study limits

Run these from the repository root with the specified R packages and unused output paths. The public table check needs only Python 3 and network access. It verifies the [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12571882.1/41586_2025_9542_MOESM3_ESM.xlsx) in memory before parsing.

```sh
Rscript --vanilla docs/literature/growth-models/compare.R /path/to/java omicsmatic.jar checks-210
# Select the separate 2.2.1 library before the next command
Rscript --vanilla docs/literature/growth-models/compare.R /path/to/java omicsmatic.jar checks-221 mixture-only
python3 docs/literature/growth-models/table3.py
```

[Direct R comparisons](literature/growth-models/compare.R) use 150 simulated subjects, two starts per two-class model, irregular visits, one missing measurement in the latent growth control and 100 bootstrap resamples for a fast mediation check. On both lcmm releases, class assignments agreed exactly and the largest absolute difference in posterior probabilities was below 5 × 10⁻¹⁶. All 14 growth and 35 mediation statistics matched the separate lavaan calls within 2 × 10⁻¹⁴.

[Supplementary Table 3](literature/growth-models/table3.py) yielded 30 comparisons across six measures and five sample definitions. Of 120 models with one to four classes, nine had a reported class below 5% and another seven had a minimum rounded to exactly 5%. Taking the displayed proportions literally, the lowest eligible BIC matched 19 of the authors' 30 highlighted choices. The 11 differences illustrate why the command reports a BIC flag separately from final selection. The authors also considered entropy and substantive interpretation. The extra five-class entry at G59–G62 is outside the specified one-to-four comparison. The calculations use published summaries. Reproducing the individual fits requires the underlying longitudinal records and exact modeling choices.
