# GWAS models, replication and sample checks

| Question | Method and supported operation |
| --- | --- |
| Do allele frequencies differ between two case groups? | [CC-GWAS](literature/gwas-models/CCGWAS.md) contrasts, genome scans and original R comparisons |
| How can I compute relatedness and test a quantitative phenotype? | [EMMAX](literature/gwas-models/EMMAX.md) kinship, association and original releases |
| How do I link regulatory intervals and overlapping positions? | [IRanges](literature/gwas-models/IRANGES.md) resizing, flank windows and overlap pairs |
| Can I use these samples? | [VerifyBamID and VerifyBamID2](literature/gwas-models/VERIFYBAMID.md) mixture estimates, chip concordance and ancestry-aware checks |
| How can I correct discovery estimates and calculate replication power? | [winnerscurse and genpwr](#replication-power) |
| How do I estimate polygenic score weights from summary data? | [lassosum2](#sparse-score-fitting) |

**Read WARNINGS.md before using results.** For SKIP3, supply the named input or install the dependency under its applicable terms. Leave execution skipped if installation is prohibited. For FAIL2, check data alignment, parameter scales and the process diagnostics. Retry in a fresh directory. A program that crashed after writing files still failed.

**Study-specific limits.** The P111 threshold is strictly below 0.005. P227 excluded values above 0.03. Preserve the boundary comparison for the appropriate version. The CC-GWAS and IRanges guides distinguish published results from independent analyses and coordinate assumptions.

## Replication power

The [metabolic health study](https://doi.org/10.1038/s41588-025-02364-2) corrected discovery effects using a bootstrap, transformed the T2D estimates to odds ratios, then calculated replication power. These commands separate the two software steps. The conversion between them needs the appropriate study design.

### Correct discovery effects

Supply a TSV with unique `variant` identifiers, `beta` and positive `se`. Include the full discovery ranking. Use the [original BR_ss function](https://github.com/amandaforde/winnerscurse/blob/2ed00bb119a5445e6a2985c0b6bf37a3068b9560/R/BR_ss.R) from winnerscurse 0.1.1. The program needs more than five observations and sufficient variation in the z scores to fit the smoothing spline. The example uses the default seed 1998. The study did not identify its seed.

```sh
java -jar omicsmatic.jar study-stats winnerscurse --input discovery.tsv --rscript /path/to/Rscript --seed 1998 --out corrected
```

Read `corrected_beta` from `results.tsv`. The exported SE is the original one. Output follows the package's absolute z-score ordering. A conditional-likelihood correction is a different estimator. Two seeded comparisons of 1,500 variants each matched all corrected effects and identifiers exactly.

### Estimate power

Use a tab-separated table like the following. The two rows illustrate the input format.

```tsv
id	family	n	maf	effect	alpha	true_model	test_model	sd_y	case_rate
size	linear	10000	0.15	0.2	0.05	additive	additive	5	NA
disease	logistic	10000	0.15	1.2	0.05	dominant	2df	NA	0.25
```

Use unique IDs and orient the effect to the minor allele with frequency in (0, 0.5]. For a linear model enter the beta and positive outcome standard deviation. For a logistic model enter the positive odds ratio and the fraction of cases in the sample, strictly between zero and one. Use additive, dominant or recessive inheritance for either model. The test also accepts `2df` for the genotypic test.

```sh
java -jar omicsmatic.jar study-stats genpwr --input scenarios.tsv --out power
Rscript --vanilla tools/literature/gwas_models/genpwr_original.R scenarios.tsv original-power
```

Java evaluates expected likelihoods using Hardy–Weinberg genotype frequencies. It computes the reduction in Gaussian residual variance or solves the weighted logistic score equations. Use the second command if the original R optimizer matters. [genpwr 1.0.4](https://cran.r-project.org/package=genpwr) uses [a numerical optimizer](https://github.com/cran/genpwr/blob/51c256c4ce838a132b56287b63a6db579eb925b0/R/logistic_mle_function.R) for additive logistic tests.

**Numerical differences.** In 432 scenarios, ten additive logistic tests differed by more than 0.000001 in power, with maximum absolute difference 0.000818. Across all 216 logistic scenarios Java agreed with a separate R GLM to within 2.21 × 10⁻¹³. The direct R command and Java agreed within 4.41 × 10⁻¹¹ for the 63 study sensitivity scenarios below.

**R009 replication.** All 27 flags in supplementary Table 6 agreed with applying P < 0.05 in Tables 8–9. Nine of 12 BMI and eight of 15 T2D findings replicated. The power calculation is less certain. We used N = 219,015, 32,462 T2D cases, MAC/(2N), rounded corrected effects and dominant inheritance for both truth and test. Only 5 of 15 T2D powers were within 0.005 of the reported values. The median absolute difference was 0.08144 and the maximum was 0.28770. Of the four BMI standard deviations tested (5, 6, 7 and 8), 5 gave the smallest median absolute difference (0.0341). No fitted SD is inferred. Sparse counts, incomplete discovery rankings, the unknown seed and uncertainty about conversions and variance prevent exact reconstruction.

## Sparse score fitting

```sh
java -jar omicsmatic.jar study-stats lassosum2 --input effects.tsv --ld signed-ld.tsv --out fit
```

Supply one row per variant with `variant beta beta_se n_eff` as tab-separated column names. The LD table uses `variant1 variant2 r`. Include a unit diagonal for every variant and at most one row per unordered off-diagonal pair. Omit zero correlations. Align the signed correlations to the effect alleles before fitting. The sparse representation saves memory. It does not check that the matrix is positive semidefinite.

The default grid uses `--delta 0.001,0.01,0.1,1 --nlambda 30 --lambda-min-ratio 0.01 --dfmax 200000 --maxiter 1000 --tol 0.00001`. Read the model status and iteration counts in `grid.tsv` before using the variant weights in `results.tsv`. Diverged models have NA weights. Limits on iterations or nonzero weights leave the last iterate. The iteration counter follows the [upstream loop](https://github.com/privefl/bigsnpr/blob/4bc7f817640d393c7c3997c1a675509c2ea78b6c/src/lassosum2.cpp) and can reach maxiter + 1. If no model converges, the run fails. Select a converged model using separate validation data.

For a 60-variant control, [bigsnpr 1.12.21](https://privefl.github.io/bigsnpr/reference/snp_lassosum2.html) and Java agreed on the status, iteration count and sparsity of all 120 models. Of these, 95 converged and 25 diverged. The maximum absolute difference in finite weights was below 1.91 × 10⁻¹⁶.

The [Taiwan study](https://doi.org/10.1038/s41586-025-09350-y) used 80,000 participants for training and 20,000 for validation. In supplementary Tables 9 and 10 the median unadjusted binary AUC was 0.53349 for lassosum2 and 0.54053 for LDpred2. Lassosum2 had the higher AUC for 59 of 265 traits. For continuous traits the corresponding median R² values were 0.05940 and 0.06507, and lassosum2 was higher for 5 of 24. These comparisons use the published values. Re-estimating participant scores requires individual data.

## Repeat the checks

For the optional R comparisons use a dedicated library and an R installation with the needed compilers. We tested R 4.6.1. The following commands install the comparison packages if installation is permitted.

```r
install.packages(c("remotes", "jsonlite", "nleqslv", "bigsparser", "ggplot2", "dplyr", "scam"))
remotes::install_version("bigsnpr", "1.12.21", upgrade="never")
remotes::install_github("amandaforde/winnerscurse@2ed00bb119a5445e6a2985c0b6bf37a3068b9560", upgrade="never")
remotes::install_github("cran/genpwr@51c256c4ce838a132b56287b63a6db579eb925b0", upgrade="never")
```

Run these from the project root with a Java 17 or newer executable, the packaged JAR and new output paths. The Python workbook check uses the standard library. Supply `--local DIRECTORY` to use the four [public workbooks with recorded hashes](literature/gwas-models/COMPARISONS.json) from disk. Otherwise the checker fetches them from PMC.

```sh
Rscript --vanilla tools/literature/gwas_models/gwas_models.R /path/to/java omicsmatic.jar controls
python3 tools/literature/gwas_models/public_studies.py --jar omicsmatic.jar --out tables
```
