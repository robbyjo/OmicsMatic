# Fixed-effect contrasts and family predictions

Use `gcta-tools fixed-contrast` to calculate named linear contrasts, fit a small generalized least squares model with known covariance, or predict a marginal effect from two family coefficients. The command also reads completed GCTA fits and can launch one tested multiple-GRM analysis.

**Check `WARNINGS.md` and `analysis-status.json` in the output directory.** If the original covariance is unavailable, select `points` and report only the estimate. Substituting zero covariance can radically change uncertainty. A missing prerequisite returns **SKIP3**. Supply the named files or runtime where permitted and retry in a new output folder. **FAIL2** means the analysis failed. Check the headers, labels, units, convergence and matrix precision. Discard partial output from a failed run. No runtime is downloaded automatically.

## Predict a population effect

Use UTF-8 tab-separated files with headers, unique IDs and finite numbers. For example, save this synthetic row as `pairs.tsv`.

```tsv
id	beta_within	se_within	beta_between	se_between	covariance	mean_size	lambda
Y	2	3	-1	2	-3	2	1
```

```sh
java -jar omicsmatic.jar gcta-tools fixed-contrast --format family --input pairs.tsv --out prediction
```

In `results.tsv`, the prediction is 1.25 and its variance is 6.75. The authors use the coefficient of the individual predictor, then the coefficient of the family mean in the same model. Check this parameterization carefully before using results from a centered model. Keep both coefficients on the same scale. For T2D the logistic coefficients are on the log-odds scale.

With mean sibship size n and residual-to-family variance ratio λ, set c = (1 + λ/n)/(1 + λ). The prediction is a + c b and its variance is SE(a)² + c² SE(b)² + 2 c Cov(a,b). The final term is reported separately. The implementation uses an algebraically equivalent form for stability near cancellation. The calculation treats n and λ as fixed. See [the authors’ equations](https://github.com/mcps-analysts/Within-family-effect-of-ancestry-on-complex-traits-in-a-Mexican-population/blob/6f101ccdd399794e86182d4acc3deec99e542fa8/6.%20Prediction.R#L18-L59).

- For `--format points` supply only `id beta_within beta_between mean_size lambda`. This explicit mode omits variance, intervals and tests.
- For `family`, optionally add both `observed se_observed`. The two-sided difference test assumes independent estimates. **Leave these columns out for overlapping samples.**
- To estimate the profile in Java, replace the `mean_size lambda` columns with the command option `--families ancestry.tsv`. Supply `Fam_ID n_sib ANC1` per individual. Use a separate file and run for each predictor profile. A Gaussian REML model fits `ANC1 ~ 1 + (1 | Fam_ID)`. The family size mean uses the first declaration per family, omitting missing first declarations. Check discrepancies between declared and fitted counts. Singular profiles fail. This step is separate from fitting the outcome.
- For any of the four fitted model routes below, use `--predictions pairs-map.tsv` with `id within between mean_size lambda`. Here `within` and `between` contain **term names**. The same optional family and observation rules apply. Choose either predictions or contrasts per invocation.

## Work with a fitted model

```sh
java -jar omicsmatic.jar gcta-tools fixed-contrast --format log --input result.log --hsq result.hsq --terms terms.tsv --contrasts weights.tsv --out wald
java -jar omicsmatic.jar gcta-tools fixed-contrast --format gls --input design.tsv --covariance V.tsv --contrasts weights.tsv --out fit
java -jar omicsmatic.jar gcta-tools fixed-contrast --format effects --input fit/effects.tsv --covariance fit/covariance.tsv --contrasts weights.tsv --out repeat
```

Example `weights.tsv` for two contrasts follows. Each ID defines a weighted sum. Supply each term once per sum. Unlisted terms have weight zero. The output includes model-based SE, variance, z, unadjusted two-sided Wald p and 95% normal limits.

```tsv
id	term	weight
sum	within	1
sum	between	1
difference	within	1
difference	between	-1
```

| Format | Inputs and limits |
|---|---|
| `effects` | `term beta se` and a full-precision coefficient covariance headed `term` followed by all coefficient names. Check that the diagonal agrees with squared SEs. For separately rounded GCTA output use `log`. |
| `gls` | `id y` followed by numeric design columns. Include a column of ones for an intercept. Supply the actual observation covariance including its scale, headed `id` followed by sample IDs. Dense Cholesky whitening and scaled QR require full rank, more observations than terms and at most 2,048 observations. No variance component estimation. |
| `log` | One converged GCTA 1.94.3 or 1.95.1 text log with `--reml-est-fix-varcov`, its matching `.hsq`, and the ordered term map below. Each report is limited to 64 MiB. Live validation used 1.95.1. |
| `reml` | Prepared GCTA input files and a separately installed, verified Windows executable. See below. |

The Java matrix inputs use a row key matching the column labels. Row and column orders may differ. Use symmetric positive definite matrices and at most 512 distinct terms. The fitted routes save `effects.tsv` and `covariance.tsv` along with the requested results. Review the recorded input hashes. Keep raw model output private.

### Check the term map

The [GCTA source](https://github.com/JianYang-Lab/GCTA/blob/445a26a746225ba77d179ea522edc27e0cb02003/main/est_hsq.cpp#L830-L918) writes the fixed-effect covariance block to the log. The `.hsq` confirms the coefficient and SE sequence. The sampling covariance of variance components is a separate block. Map **every** position using the original design, including quantitative predictors, categorical levels and the reference category. The following map applies only to the synthetic control.

```tsv
source	term
mean	mean
X_2	age
X_3	within
X_4	between
X_5	groupB
```

GCTA rounds estimates, SEs and covariance entries separately. Contrasts use the printed matrix. Family predictions use printed SEs and off-diagonal covariance. If a nuisance variance rounds to zero, the full matrix may fail. Add an explicit `include` column with 1 for each retained term and 0 for each excluded term. The command still checks the complete coefficient sequence and rounded diagonals, records exclusions and tests the retained principal submatrix. This selects coefficients from an existing fit. It leaves the fitted model unchanged.

### Run the tested GCTA profile

```sh
java -jar omicsmatic.jar gcta-tools fixed-contrast --format reml --gcta /path/to/gcta64.exe --input pheno --qcovar qcovar --covar covar --mgrm mgrm --terms terms.tsv --predictions pairs-map.tsv --out reml
```

Use the native GCTA FID/IID text formats for phenotype and covariates. Supply at least two distinct prefixes in `mgrm`, one per line, relative to that list or absolute. Avoid spaces in the resolved prefixes. Each must have `.grm.id`, `.grm.bin` and `.grm.N.bin`. The adapter runs `--reml --reml-est-fix-varcov --reml-no-constrain --thread-num 1`. The default timeout is 3,600 seconds, adjustable via `--timeout`. **Inspect negative variance components in `result.hsq` before interpretation.** The adapter neither constrains the fit nor silently substitutes a different executable. It does not construct the authors’ relationship matrices.

## What the R023 controls establish

[Wang et al., Nature (2026)](https://doi.org/10.1038/s41586-026-11039-9) reported GCTA 1.94.3. The [authors’ REML script](https://github.com/mcps-analysts/Within-family-effect-of-ancestry-on-complex-traits-in-a-Mexican-population/blob/6f101ccdd399794e86182d4acc3deec99e542fa8/3.%20REML%20analysis.sh) and prediction code guide the tests. We had access to public aggregates and ran no participant-level analysis.

**Published data.** The verifier reads Supplementary Tables 3, 4 and 10 and the [Figure 3b source data](https://pmc.ncbi.nlm.nih.gov/articles/PMC7619614/#Fig3). All 45 observed coefficient and SE pairs match S3. Using S4 coefficients, 38,274 / 16,187 for n and the rounded Extended Data Table 3 ratios (0.014 IAM, 0.064 AFR, 0.227 EAS), Java predicts all 45 points. The largest absolute differences from the figure were 0.000368 or less for the 42 quantitative rows and 0.003803 or less for the three logistic T2D rows. The verifier does not infer missing covariances from the figure.

**The printed precision matters.** These are the logistic T2D estimates marked `T2D#`. The binary-scale GCTA panel is separate. S10c provides the off-diagonal covariance. The main check uses the upper cell in each pair and the printed SEs from S4. A separate sensitivity check uses square roots of the S10c diagonal values. The report preserves both triangles, including small discrepancies.

| Panel | Java estimate | Figure estimate | SE using S4 | SE using S10c diagonal | Figure SE |
|---|---:|---:|---:|---:|---:|
| IAM | 2.173743 | 2.177546 | 0.149961 | 0.197537 | 0.197548 |
| AFR | 2.670211 | 2.672481 | 1.372712 | 1.352945 | 1.353013 |
| EAS | 1.565942 | 1.566735 | 1.738903 | 1.750098 | 1.750190 |

**Synthetic data.** The verifier generates 266 observations in 76 families and two small covariance matrices. The GCTA 1.95.1 run and log reimport produced identical tables. The unconstrained residual component was −0.314848. This numerical control is unsuitable as a fitted biological model. Reconstructing the observation covariance from printed components gave a maximum coefficient difference of 0.00001372 from GCTA. Java and R agreed within 10⁻⁹ for GLS coefficients, SEs, all 25 covariance cells and six contrast rows. The separate ancestry fit and the authors’ R prediction equations agreed with Java within 10⁻⁶. [Inspect exact differences and source hashes](gcta-fixed-contrast/RESULTS.json).

### Repeat the checks

Use Python 3.11 or later, a built JAR, R with lme4 (tested with R 4.6.1 and lme4 2.0.6), and a scratch path without spaces. Set `R_LIBS` if required. Download the following where permitted.

1. Get [the supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC7619614.2/41586_2026_11039_MOESM3_ESM.xlsx), [the figure workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC7619614.2/41586_2026_11039_MOESM6_ESM.xlsx) and [6. Prediction.R](https://raw.githubusercontent.com/mcps-analysts/Within-family-effect-of-ancestry-on-complex-traits-in-a-Mexican-population/6f101ccdd399794e86182d4acc3deec99e542fa8/6.%20Prediction.R) in one folder. Keep original names and bytes. The verifier checks the script hash before running the selected equations on synthetic data.
2. Obtain [GCTA](https://yanglab.westlake.edu.cn/software/gcta/) 1.95.1 for Windows x86-64. The tested ZIP has SHA-256 `e3f5062e4d7a006e8576b1cf60d0b0975cd9cf184db546fef970fb355436dc91`. The executable has SHA-256 `0e14938080cc1353d6c5391819a4f9782737892c69e40c4beb67829e044344b3`. If installation is unavailable, skip this runtime check. The five native input modes remain usable independently.
3. Run the verifier from the repository root. Replace the example paths. Use a new output folder. The output contains the generated data, comparison tables and a machine-readable report.

```sh
python -B tools/literature/fixed_contrast/verify.py --jar build/cli/omicsmatic-0.4.1.jar --gcta C:/tools/gcta64.exe --sources C:/check/inputs --out C:/check/new
```
