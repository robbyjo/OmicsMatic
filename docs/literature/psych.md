# Trait correlations, exploratory factors and mediation

Run these four operations with the Java JAR alone. Keep inputs as tab-separated text with unique, unpadded column names. Use a new output directory for each run. See the [published checks](psych/RESULTS.json).

**Read `analysis-status.json` and `WARNINGS.md` before using a result.** Exit 3 means skipped. Restore the named input or supply enough observations with variation. Exit 2 means failed. Check the named column, matrix, model or option and retry in a fresh directory. Neither outcome supplies partial estimates. The project does not install R automatically for these native commands.

## Sampling adequacy and exploratory factors

```sh
java -jar omicsmatic.jar psych kmo --input S_Stand.tsv --out adequacy
java -jar omicsmatic.jar psych fa --input S_Stand.tsv --factors kaiser --cutoff 0.30 --out selected
java -jar omicsmatic.jar psych fa --input S_Stand.tsv --factors 4 --out comparison
```

Start the header with `trait` or `id`, followed by at least three trait names. Use the same row labels in that order. Supply a finite, symmetric, positive-definite covariance or correlation matrix. Covariances are converted to correlations. Do not supply the LDSC sampling covariance V. [Example matrix](factor-gwas.md). Check redundancy or insufficient precision if the matrix is singular. This command fails instead of using a fallback inverse.

Both commands give overall and individual sampling adequacy in `kmo.tsv`, the standardized precision in `image.tsv` and its covariance counterpart in `image-covariance.tsv`. Undefined ratios remain NA. [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/#Sec17) used psych 2.1.9 and considered values above 0.5 adequate. The public check uses rounded Figure 1a correlations with the original orientation of HDL and compares all eight measures with Supplementary Table 5.

For `fa`, specify an integer count or `kaiser` to select eigenvalues strictly above one. Inspect `eigenvalues.tsv` before interpreting close calls. The ML fit starts with inverse precision diagonals and bounds uniquenesses at 0.005 and 1. The Java solver minimizes the profiled likelihood using projected BFGS. Direct oblimin uses zero gamma, no row normalization, identity start and a projected-gradient stopping threshold of 1e-5. One factor needs no rotation. Factor signs and order can vary across numerical implementations. The command applies positive column sums and orders factors by their contributions with factor correlations included.

| Output | Interpretation |
| --- | --- |
| `loadings.tsv` | Pattern loading, structure correlation, absolute loading at least the cutoff, and regression score weight. All values are retained. |
| `phi.tsv`, `traits.tsv` | Factor correlations, communalities and residual variances. Compare the fitted ML uniqueness with the residual variance at a bound. |
| `variance.tsv` | Squared pattern sums and cumulative proportions as printed for loadings. The final column accounts for correlated factors. |
| `fit.tsv`, `residuals.tsv` | Residual summaries, convergence and off-diagonal differences. The psych discrepancy restores unit diagonal before evaluation. The last column preserves the minimized objective. |

**Omit `--observations` for GWAS with no common sample size.** Only a justified common N supports the corrected chi-square, P value and BIC. Check boundary estimates, and use structure correlations when an oblique pattern coefficient exceeds one.

[P131](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553304/#Sec15) specifies ML and oblimin. Its [software list](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM2_ESM.pdf#page=1) names psych 2.4.6.26. [Extract](../../tools/literature/psych/study.py) the 16 physical traits from Figure 2, excluding MDD. The two triangles agree within 1e-15. The checker uses the lower triangle and compares both four and five factors with ST4 and ST5. **The value 16 for N is a numerical reconstruction of ST5 from chi-square, BIC and degrees of freedom. It counts traits. Do not report it as the number of people or use the resulting P values as participant-level inference.** The original LDSC object and the analysis script for this exploratory fit were unavailable.

## Ordinal measurements

```sh
java -jar omicsmatic.jar psych polychoric --input scores.tsv --columns Braak,CERAD,CAA --out ordinal
```

Supply integer scores spanning at most eight levels, one observation per row. Use NA for missing measurements. Explicitly recode any missing value sentinel, including the P130 study's -1, before running. If you omit `--columns`, all columns are measurements. Exclude identifiers and constant variables. With equal maxima, marginal thresholds use all available observations and ignore `--correct`. Unequal maxima select pair-specific margins and a 0.5 empty-cell correction by default. Set `--correct 0` to disable this. Review the cut points in `thresholds.tsv` and effective pair counts and corrections in `pairs.tsv`. Inadequate overlap skips the run. Invalid corrected cut points fail the analysis.

The two-step Gaussian estimator integrates the bivariate normal density over the observed categories and searches over the correlation. The two-stage fit excludes standard errors, sampling weights and joint threshold estimation. When smoothing is needed, compare `raw-rho.tsv` with `rho.tsv`. The latter supplies complete-linkage clustering of Euclidean row profiles, recorded in `order.tsv` and `tree.tsv`. Negative child numbers indicate one-based leaves and positive numbers indicate prior merges.

[P130's script](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/manuscript/figure_S1_dendrogram.R#L7-L37) uses polychoric correlations for the dendrogram. The [reporting form](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549054.1/41588_2024_1939_MOESM2_ESM.pdf#page=2) specifies psych 2.3.3. See the [separate printed-figure check](pheatmap/P130.md). The original records were unavailable. This command does not reproduce the script's separate polycor significance tests.

## Linear mediation

```sh
java -jar omicsmatic.jar psych mediate --input observations.tsv --exposure X --mediator M --outcome Y --adjust Z1,Z2 --iterations 500 --seed 125 --out effects
```

Use raw complete numeric observations. Omit `--adjust` for unadjusted models. The coefficients table gives the exposure-to-mediator and conditional mediator-to-outcome slopes, the total effect, the adjusted direct effect and their indirect pathway product. The bootstrap table compares the difference between total and direct coefficients with the product in each resample. The summary gives the bootstrap mean, sample SD and 95% percentile limits using serial R 4.x resampling and type 7 quantiles. Check singular draws and model assumptions. No interaction, moderation, binary-link or multiple-mediator model is fitted.

[P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/#Sec61) cross-checked estimates between two R packages. Its psych release and participant data are unavailable here. The numerical controls use psych 2.4.6.26 on synthetic data. These checks establish no causal effect.

## Reproduce the checks

Use Python 3.11+, Java 17+ and R with three isolated libraries named `legacy`, `ordinal` and `current` below one directory. Install the corresponding psych versions listed above from the [CRAN archive](https://cran.r-project.org/src/contrib/Archive/psych/), with GPArotation 2026.8-2 and mnormt 2.1.2. These dependency versions describe the validation environment. If installation is unavailable, skip these comparisons. See [reference.R](../../tools/literature/psych/reference.R) and [compare.py](../../tools/literature/psych/compare.py).

```sh
python -B tools/literature/psych/study.py --out study
python -B tools/literature/psych/compare.py --study study --rscript Rscript --libs libraries --java java --jar omicsmatic.jar --out checks
```

Use new folders. The comparison reads the P150 matrix in the local guide and verifies the public Table 5 workbook. Keep the reported rounding and reconstruction limits with any exported results.
