# Fit a REGENIE case-control model in Java

Use `regenie-tools --method bt-fit-java` for one binary trait and a sorted autosomal PLINK BED panel. It produces leave-one-chromosome-out (LOCO) predictions for [single variants](regenie-bt.md) or [gene burdens](regenie-bt-burden.md). Both fitting and testing run offline. Use [qt-fit-java](regenie-qt-fit.md) for a quantitative outcome.

**Check sample identity and coding first.** Declare the assembly, the reference allele position and the control/case codes explicitly. Use the original FAM order. Restrict the fit to the intended QC panel and cohort. Protect the resulting directory because it contains sample IDs, phenotypes, covariates and predictions.

## Run the synthetic example

From the repository root, replace `omicsmatic.jar` with the built JAR and use new output directories.

```sh
java -jar omicsmatic.jar regenie-tools --method bt-fit-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype_bin.txt --phenotype-columns Y1 --binary-coding 0/1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --genome-build b37 --allele-order last --block-size 100 --folds 5 --out fit --no-config --no-log

java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes src/test/resources/regenie/example_3chr --phenotype-columns Y1 --model fit --genome-build b37 --allele-order last --min-mac 1 --correction firth --p-threshold 0.05 --out scan --no-config --no-log
```

The example has 121 cases and 379 controls. Inspect `analysis-status.json`, `WARNINGS.md` when present, and the three diagnostic tables before testing.

| File | What to check |
| --- | --- |
| `folds.tsv` | Original FAM row, joined FID and IID, effective fold. Below 5,000 complete samples REGENIE overrides the requested fold count with one fold per person. |
| `blocks.tsv` | Chromosome boundaries, BIM row ranges and calls imputed to each marker's observed mean. Require at least two autosomes. Resolve constant or entirely missing markers before fitting. |
| `cv.tsv` | Five ridge candidates. The first minimum of mean held-out negative log likelihood wins. The selected grid value is a tuning parameter. |
| `regenie-model.json` | Check the phenotype, coding, build, requested and actual folds, and file hashes. Keep `predictions.list`, `predictions/p0.loco` and the sealed input tables together. |

Use `0/1` for controls coded 0 and cases coded 1, or `1/2` for controls coded 1 and cases coded 2. Use `NA` for missing values. Omit both covariate options for an intercept-only design. Declare categorical columns with `--categorical`. The Java fit requires at least ten cases **after** complete-case selection and at least one control. This is a stricter guard when covariates are missing. Match the prefiltered cohort before comparing to another program. At 5,000 or more complete samples, the first K−1 folds contain floor(N/K) samples and the last takes the remainder. Every fold needs case and control variation. The default is five folds.

**SKIP3** means a prerequisite was unavailable. Restore the named file or execution permission. **FAIL2** means an input, option or fit failed. Check coding, exclusions, chromosome order, fold composition, covariate rank, separation and available heap. Retry in a new directory. Neither outcome publishes a model. This command uses dense matrices in memory. For very large panels, concurrent traits, custom grids or release-specific settings, use the [original workflow](omics-2023-2026/REGENIE_WORKFLOWS.md) with the required runtime.

## How the predictions are calculated

The Java implementation follows the default [REGENIE 4.1.3 fold rule](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Data.cpp#L352-L469) and the [binary fitting code](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step1_Models.cpp#L970-L1379).

1. Regress the 0/1 response and mean-imputed genotypes on the covariates and intercept. Scale residuals by their residual standard deviations. Level 0 uses the same linear ridge grid as the quantitative fit. In leave-one-out mode use the diagonal of the ridge hat matrix to remove each person's contribution. Standardize the resulting prediction columns with denominator N−1.
2. Fit a logistic null model to the original case labels. Use its linear predictor as the offset for penalized logistic regression on the block predictions. For m columns and grid value h² the penalty is m × (1−h²)/h² × 3/π². Fit successive penalties from the preceding solution. Clip probabilities to [0.00001, 0.99999] for validation loss.
3. For leave-one-out selection apply REGENIE's one-step influence approximation to each person's coefficients. Refit the selected penalty from zero and repeat the adjustment. For K-fold prediction reuse the coefficients trained without the person's fold. Sum genetic contributions, then subtract each chromosome's contribution. The offset is excluded from these scores. Chromosomes absent from the fit, including row 23, receive the full genetic predictor. The [upstream output algorithm](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Data.cpp#L1484-L1574) uses six significant digits.

The Java solver uses a rank-checked covariate basis and Cholesky solves. Numerical behavior can differ from upstream QR for ill-conditioned or separated designs. The fitted model does not set the correction threshold for association testing.

## Study context

The [catalog](catalog-20261224/tool-uses.tsv) records 36 REGENIE uses across 34 papers. These five examples illustrate why a study's version, panel and analysis settings need separate checks.

| Study | Reported use |
| --- | --- |
| [P126, type 2 diabetes](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549050/) | Binary regression with v2 in UKB, GERA and MGBB and v3 in All of Us. Approximate Firth thresholds and MAC filters varied by cohort. |
| [P123, multiple sclerosis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/) | UKB used 3.3 and All of Us used 3.2.4. The latter used array genotypes in step 1 and whole-genome data for association testing. |
| [P088, cardiomyopathy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) | Tested two case definitions in FinnGen, UKB and MGB. Keep cohort-specific phenotype definitions. |
| [P140, educational fields](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) | Used binary REGENIE 2.2.4 with Firth correction in FinnGen. Preserve the separate MoBa analysis. |
| [R028, lichen planus](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179409/) | Used REGENIE 2.2.4 for a case-control GWAS with demographic and genotyping covariates. |

## Reproduce the validation

Only the comparison step needs upstream software. On an authorized Linux x86-64 machine, use the [pinned releases](../../tools/literature/regenie_qt/releases.json), the tracked LF fixtures and a new directory for each control set. Replace `/path/to/regenie` with the pinned 4.1.3 executable. Copy both control directories intact to the Java test environment if needed.

```sh
python3 -B tools/literature/regenie_bt/reference.py controls --allow-download
python3 -B tools/literature/regenie_bt/fit_wide.py --original /path/to/regenie --reference boundary
python3 -B tools/literature/regenie_bt/fit_verify.py --java java --jar omicsmatic.jar --reference controls --report comparison.json
python3 -B tools/literature/regenie_bt/fit_wide.py --java java --jar omicsmatic.jar --reference boundary --report cutoff.json
```

[Recorded comparisons](regenie-bt-fit/RESULTS.json) use synthetic data only. Each of 2.2.4, 3.1.1, 3.2.2, 3.2.5 and 4.1.3 produced the same 11,500 printed values on the original example. Java matched all 57,500 comparisons. Two further 4.1.3 simulations use 1/2 coding, the first reference allele, a covariate, 24 markers, 1,423 missing calls each and seven requested folds.

| Complete N | Actual folds | Selected h² | Exact printed predictions |
| ---: | ---: | ---: | ---: |
| 4,999 | 4,999 | 0.25 | 114,977 / 114,977 |
| 5,000 | 7 | 0.01 | 115,000 / 115,000 |

Using the Java model in step 2 passed 33 comparisons over 16,450 ordered association rows, including 1,097 Firth corrections. The verifier reused 11 distinct Java runs. Corrected values can differ beyond the printed precision. The limits below apply to these regression fixtures only. The verifier also allows 0.51 units of the sixth significant digit plus 2 × 10⁻⁸ for printed values.

| Statistic | Largest absolute difference | Beyond printed tolerance | Additional absolute allowance for corrected rows |
| --- | ---: | ---: | ---: |
| BETA | 0.000147506 | 699 | 0.0002 |
| SE | 0.000264849 | 412 | 0.0003 |
| CHISQ | 0.000012454 | 251 | 0.00002 |
| LOG10P | 0.000006053 | 121 | 0.00001 |

These checks measure agreement on the specified fixtures. Full study replication requires the original cohort, variant filters, covariates, analysis settings and software versions.
