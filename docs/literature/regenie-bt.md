# Case-control GWAS with REGENIE predictions in Java

[Test multiple binary outcomes in one BED scan](regenie-multi-bt.md) with matched predictions and explicit missingness.

[Fit binary predictions in Java](regenie-bt-fit.md) with `regenie-tools --method bt-fit-java` on an autosomal BED panel. Check coding and fold membership before using `--model FIT` in step 2.

[Test dominant and recessive inheritance](regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

[Test imputed BGEN probabilities](regenie-bgen.md) with matched REGENIE predictions. Check allele order, Oxford sample IDs and INFO. Review the 2.2.4 sex assignment warning before comparing historical results.

[Run single-variant tests on chromosome X](regenie-x.md) with REGENIE predictions for quantitative or binary traits. Check FAM sex, genome build, dosage compensation and chromosome 23 predictions before interpreting the results.

Use `regenie-tools --method bt-java` for the additive, single-marker test of one binary phenotype on autosomes 1–22. Supply diploid PLINK BED hard calls and matched step-1 leave-one-chromosome-out (LOCO) predictions on the logit scale. The Java command covers step 2. No additional software or network access is needed to test existing predictions.

**Check coding and correction before interpreting results.** The defaults are 0 for control, 1 for case and no correction. An uncorrected score test can be unreliable with rare alleles or imbalanced outcomes. Use the actual study settings. Review `WARNINGS.md`, `analysis-status.json` and `excluded.tsv`. A failed Firth correction never returns a substitute uncorrected association.

For [case-control gene burdens](regenie-bt-burden.md), use the same binary input model with explicit masks and bins. The shared logistic solver now damps persistent penalized steps to handle oscillation at unit leverage.

## Choose the fitted inputs

- For a single-trait binary model from [bt-fit-java](regenie-bt-fit.md) or the [upstream fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md), supply `--model FIT_DIR --genome-build b37` or `b38` and the fitted `--phenotype-columns NAME`. The reader checks version, declared build, coding, file hashes and prediction list. Do not override the sealed phenotype, covariates, coding or predictions.
- For external predictions, supply `--phenotypes FILE --phenotype-columns NAME --loco FILE`. Use `--binary-coding 1/2` if controls are 1 and cases are 2. Supply the original `--covariates FILE --covariate-columns LIST`, with any `--categorical LIST` selected from those covariates. The model includes an intercept. Categorical variables need 2–32 observed levels. Use a full-rank design. The command excludes incomplete samples before aligning predictions.
- Tables are whitespace-delimited with `FID IID` followed by named columns and `NA` for missing values. An uncompressed LOCO file starts with `FID_IID` followed by joined sample keys. Supply one numeric chromosome and its predictions per row. Use unique identifiers. The reader checks joined-key collisions against original sample pairs. External predictions alone cannot prove cohort identity, phenotype definition or genome build.

For both modes give `--genotypes BED_PREFIX`, an explicit `--allele-order`, a nonnegative `--min-mac` and a new `--out` directory. With `last`, BIM A2 is reference and A1 is counted. With `first`, A1 is reference. MAC is based on observed calls in the combined eligible sample. Apply any additional case, control, ancestry, call-rate or imputation filters separately. Missing calls are imputed at the observed mean for testing.

## Score and corrections

For each chromosome, fit a logistic null model with its LOCO prediction as a fixed offset. For fitted probabilities `p`, set `W = diag(p × (1 − p))`. Regress the genotype on the covariates with weights W and retain the residual `r`. The score is `U = r′(y − p)` and its information is `V = r′Wr`. The null normal equations permit using the unprojected genotype in the sparse numerator. The reported score estimates are `U/V` and `1/sqrt(V)`. The one-degree-of-freedom statistic is `U²/V`.

| Option | What is fitted |
| --- | --- |
| `--correction none` | Score test only. Omit the threshold and Firth switches. |
| `--correction firth` | Fit the covariates and marker jointly. Fit the constrained null with the marker coefficient fixed to zero. Both likelihoods include half the log determinant of the full information matrix. |
| `--correction firth-approx` | Fit a penalized covariate null per chromosome. Hold those fitted logits fixed and fit only the weighted residual marker, with its one-dimensional penalty. |

For either Firth method supply `--p-threshold P`. Only a score P value **strictly below** P triggers correction. Use a positive threshold in the [original CLI range](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Regenie.cpp#L1135), at most 0.999999. The corrected statistic is twice the penalized log likelihood gain. By default the corrected SE uses the unpenalized information at the alternative estimate. `--firth-se true` computes `abs(BETA)/sqrt(CHISQ)` for positive statistics.

**Version matters for approximate Firth.** The default uses all complete samples as in [2.2.4](https://github.com/rgcgithub/regenie/blob/v2.2.4/src/Step2_Models.cpp#L912-L969). To use the [4.1.3 carrier optimization](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step2_Models.cpp#L1161-L1225), set `--approx-carriers true`. For sparse BED markers with MAC below 50 this restricts the single-marker likelihood contrast and penalty to carriers. Sparsity is evaluated on the minor-allele dosage after imputation, with at most half the samples nonzero. Effects are restored to the requested allele orientation.

## Reproduce the checks

The commands below use the repository's synthetic data with 121 cases and 379 controls. Substitute your executable JAR for `omicsmatic.jar`. Generate controls on Linux x86-64 with Python 3 and LF fixture bytes. The [generator](../../tools/literature/regenie_bt/reference.py) downloads five [pinned upstream releases](../../tools/literature/regenie_qt/releases.json) only when permitted with `--allow-download`, verifies both archive and executable hashes and runs each with one thread in temporary storage. If execution is unavailable, skip reference generation. Transfer only the generated controls for local verification.

```sh
python3 -B tools/literature/regenie_bt/reference.py controls --allow-download
```

The first two examples follow the thresholds and SE convention in the [P126 diabetes study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549050/), using representative v2 and v3 releases. The third runs full Firth.

```sh
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype_bin.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --binary-coding 0/1 --allele-order last --loco controls/2.2.4/binary.loco --min-mac 3 --correction firth-approx --p-threshold 0.999 --firth-se true --out p126 --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype_bin.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --binary-coding 0/1 --allele-order last --loco controls/3.2.5/binary.loco --min-mac 5 --correction firth-approx --p-threshold 0.05 --firth-se true --out aou --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype_bin.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --binary-coding 0/1 --allele-order last --loco controls/4.1.3/binary.loco --min-mac 1 --correction firth --p-threshold 0.05 --out full --no-config --no-log
```

In `results.tsv`, `ALLELE1` is the counted allele, `A1FREQ` is its frequency and `N` counts observed genotypes. Read `SCORE_LOG10P` for the uncorrected negative log10 P value and `CORRECTION` for the method used. `BETA`, `SE`, `CHISQ` and `LOG10P` refer to the selected test. The uncorrected effect is a one-step score estimate. Consult `manifest.yaml` for fitted sample counts, thresholds, input hashes and correction totals.

**SKIP3** means a prerequisite is unavailable. Restore the indicated file or runtime. **FAIL2** means the analysis failed. Check sample identities, class counts, LOCO scale, design rank, allele order and input integrity before retrying with a new directory. For SPA or exact original version behavior use the [upstream adapter](omics-2023-2026/REGENIE_WORKFLOWS.md). For quantitative traits use [qt-java](regenie-qt.md).

## Validation and limits

Use Python 3, Java 17 or later and base R. The [verifier](../../tools/literature/regenie_bt/verify.py) checks the original release controls and calls an [independent R calculation](../../tools/literature/regenie_bt/check.R).

```sh
python3 -B tools/literature/regenie_bt/verify.py --java java --jar omicsmatic.jar --controls controls --rscript Rscript --out verification
```

The replay compares 16,450 ordered associations from 33 runs on 2.2.4, 3.1.1, 3.2.2, 3.2.5 and 4.1.3. Each release fits its own predictions. All five prediction files had identical SHA-256 on this example. The checks include allele reversal, masking one call in thirteen, MAC filtering, full and approximate Firth, and corrected SE. Of 1,097 corrected results across these runs, four exercise the sparse carrier optimization. In the two P126 examples all 500 and 22 of 500 markers respectively crossed their score thresholds.

**Numerical differences remain.** Java uses Fisher scoring with step halving and a tighter convergence criterion. The original [Firth implementations](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step2_Models.cpp#L1161-L1255) have release-specific stopping rules. The table shows the largest absolute differences from the printed controls and counts beyond the verifier's rounding allowance. Repeated marker tests across runs count separately.

| Field | Maximum absolute difference | Beyond rounding allowance | Absolute regression limit for corrected rows |
| --- | ---: | ---: | ---: |
| BETA | 0.000148 | 699 | 0.0002 |
| SE | 0.000265 | 412 | 0.0003 |
| CHISQ | 0.0000125 | 251 | 0.00002 |
| LOG10P | 0.00000606 | 121 | 0.00001 |

These are fixture-specific regression limits. The verifier also permits 0.51 units of the sixth significant digit plus 2 × 10⁻⁸ for printed results. It checks marker identity, alleles, N, test type and correction choice separately. Inspect `verification/comparison.json` for per-run differences. The independent base R calculation decodes the BED and checks the score, full Firth and sparse approximate runs on 4.1.3 predictions. Maximum absolute error across the numerical comparisons was below 1 × 10⁻⁹. Use the authors’ exact runtime and options for release-sensitive work.

## How the studies used REGENIE

The [catalog](catalog-20261224/tool-uses.tsv) includes 36 uses across 34 papers. Examples relevant to this operation include [P088 cardiomyopathy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/), [P123 multiple sclerosis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/), [P140 FinnGen educational fields](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) and [R028 lichen planus](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179409/). The [P107 Alzheimer analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) used dosage data and needs the original dosage path.

P126 reports approximate Firth with SE adjustment and a threshold of 0.999 for UKB, GERA and MGBB and 0.05 for All of Us. Preserve the cohort-specific MAC, covariates and sample restrictions when using those data. The examples demonstrate the statistical settings on synthetic hard calls. They do not recreate the study's imputation, individual-level cohorts, original software patch levels or subsequent meta-analysis.
