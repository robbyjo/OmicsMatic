# Calibrate six polygenic scores and summarize disease prevalence

`prs-validation calibrate` fits the [P191](prs-calibration/P191.md) model locally in Java. It takes raw score sums and a participant roster with ancestry principal components (PCs). It estimates a separate expected score and standard deviation for each person and condition. If binary outcomes are available, it also reports prevalence within score deciles as in Figure S7.

**Keep participant-level outputs private.** Review relatedness exclusions, the source and scale of the PCs, and the build and effect alleles used for scoring. Do not interpret a standardized score as an absolute disease probability. The study fits these models on the full eligible roster before the later prediction split. Its decile summaries describe that roster.

[Calculate raw scores in Java](aouprs.md) from prepared weights and GRCh38 genotypes or supply verified sums from [AoUPRS](https://github.com/AhmedMKhattab/AoUPRS). Check the representation and coverage before calibration. Hail 0.2.130 identifies the coordinate conversion software. The study does not specify an AoUPRS release.

## Try the command

Use a JAR built with `gradlew.bat executableJar` or `./gradlew executableJar`. Only the synthetic data generator requires Python 3.11 or newer. Run the following from the repository root with fresh output directories.

```sh
python tools/literature/prs_calibration/verify.py --example --out example-pgs
java -jar build/cli/omicsmatic-0.4.1.jar prs-validation calibrate --input example-pgs/wide.tsv --out calibrated-wide --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar prs-validation calibrate --input example-pgs/roster.tsv --score-dir example-pgs/scores --out calibrated-joined --no-config --no-log
```

Both examples should retain the same 492 of 513 synthetic people. Expect 21 exclusions and 60 decile rows. The example CSVs have different row orders and include an extra sample outside the roster to test the join. The five output tables should agree exactly.

## Prepare the input

Use a UTF-8, tab-separated file with an explicit header. Each row represents one person. Column order is flexible. Keep the intended participant order so that tied scores are ranked consistently.

| Required input | How it is used |
| --- | --- |
| `person_id` | Unique, nonmissing text, up to 256 characters without whitespace. Keep leading zeroes. |
| `sex_at_birth` | Exact `Female` retains the breast cancer score and exact `Male` retains the prostate cancer score. All other values mask both after the complete-case check. |
| `PC1` through `PC15` | All 15 are required for eligibility. The fitted models use PC1 through PC10 as supplied, without centering or scaling. Use the study-provided ancestry PCs. Its GWAS PCs were fitted separately. |
| Six raw scores | Supply one column per trait named `<trait>_pgs_uncalibrated`, or use the CSV option below. |

The exact trait names are `asthma`, `ckd`, `coronary_heart_disease`, `hypercholesterolemia`, `breast_cancer` and `prostate_cancer`. For prevalence, supply all six trait names as columns containing 0 for control, 1 for case or a missing value. Omit all six to calibrate without outcomes. Use `NA` or an empty field for a missing number. Supply finite values otherwise.

With `--score-dir`, supply six uncompressed files named `<trait>_scores.csv`. The command matches each CSV's `s` to `person_id` and takes `sum_weights` directly. It ignores other fields, including `N_variants`. The study reads these sums from AoUPRS exports. Coordinate liftover and raw genotype scoring are upstream steps. Do not combine this option with wide raw scores. Duplicate IDs fail. Extra CSV samples outside the roster are counted and ignored. Missing matches are treated as missing raw scores.

The study excludes anyone missing **any** of the six raw scores or 15 PCs, even an otherwise inapplicable cancer score. Sex-specific masking follows this check. A missing outcome only removes a row from that condition’s decile summary. Supply files up to 512 MiB each with at most one million rows. A separate heap check may require a larger Java heap such as `java -Xmx4g -jar …`. Avoid splitting the roster into batches since this changes the fit.

## Check the fit

For each condition, let *x* contain an intercept followed by the first ten PCs. The model uses mean *μ* = *xβ* and variance *v* = exp(*xγ*). The returned score is (*y* − *μ*) / √*v*. BFGS minimizes the sum of log(√*v*) + (*y* − *μ*)² / (2*v*) over people with a usable score. The intercepts start at the mean and log sample variance. Other initial coefficients are zero. The implementation uses the analytical gradient and the stopping and restart rules of [R optim](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/optim.html).

| Output | Interpretation |
| --- | --- |
| `exclusions.tsv` | Excluded IDs with counts of missing PCs and names of missing raw scores. Check this file before using the fit. |
| `calibrated.tsv` | Retained IDs in input order and six `<trait>_pgs` columns. Masked scores are `NA`. |
| `models.tsv` | Per-trait counts, estimated rank, loss without the normal constant, function and gradient evaluations and convergence. Rank uses the normalized design cross-product with a relative singular-value threshold of 10⁻¹⁰. Rank is diagnostic and does not drop columns. |
| `coefficients.tsv` | Intercept and ten PC coefficients for both the mean and log variance. |
| `deciles.tsv` | Only when outcomes are provided. Rows contain a one-based decile, mean calibrated score, cases, total, prevalence, standard error and unclipped normal limits. Ties can cross decile boundaries in input order. Suppress sensitive small cells before sharing. |

**Check `WARNINGS.md`, the terminal, `analysis-status.json` and `manifest.yaml`.** A model marked `ITERATION_LIMIT` reached 100 gradient evaluations. The notebook retains the last fit. Treat those results as provisional and check scaling, PC rank and available observations. Review rank warnings even for converged fits.

- Exit 3 (`SKIP3`) means an input is unavailable. Restore the named file or correct its path.
- Exit 2 (`FAIL2`) means the run failed. Check the schema, keys, sample size, variance, numerical range and output directory. Each condition needs at least two usable scores with positive finite sample variance. Retry in a fresh directory. No partial result tables are admitted on failure.

## Independent comparison

The [verification summary](prs-calibration/RESULTS.json) compares generated data with the original R calibration function and data-frame transformations from the [authors’ notebook](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/blob/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/h_analysis_of_survey_data_and_regressions.ipynb). Save the raw notebook at the exact linked revision as `study.ipynb`. The verifier checks its SHA-256 before extracting computations from cells 59, 62 and 97. It does not run notebook setup, cloud access or plotting code. It uses Rscript with dplyr and Python with assertions enabled.

```sh
python tools/literature/prs_calibration/verify.py --jar build/cli/omicsmatic-0.4.1.jar --notebook study.ipynb --out pgs-check
python tools/literature/prs_calibration/scale.py --jar build/cli/omicsmatic-0.4.1.jar --notebook study.ipynb --out pgs-large-check
```

The first command checks both layouts, exact IDs, missing masks, convergence codes, coefficients, scores, decile counts, prevalence and intervals. It also checks five failure cases. An additional control deliberately varies the scales of the ten PCs to exercise the iteration limit. The second is an optional, more memory-intensive comparison using generated data at the study's reported sample size. These are software checks. The controlled cohort and its original results were unavailable.

### Numerical results and limits

With R 4.6.1 and dplyr 1.2.1, the three ordinary controls compared 18,560 numeric scores. The largest absolute score error was below 5 × 10⁻¹¹. Java used 119 objective evaluations for prostate cancer on the first control and R used 118. Both used 29 gradient evaluations and reported convergence. The uneven-scale control reached 100 gradient evaluations for the same five of six traits in both implementations. Those fits intentionally remained provisional.

The large control retained 171,614 simulated people. The largest difference across 856,184 nonmissing calibrated scores was below 1.3 × 10⁻¹⁰. All 60 case and denominator counts agreed. The known masks, input order and complete-case checks were tested separately from floating-point tolerance.
