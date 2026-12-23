# Chromosome X association with REGENIE predictions

[Test dominant and recessive inheritance](regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

[Test imputed BGEN probabilities](regenie-bgen.md) with matched REGENIE predictions. Check allele order, Oxford sample IDs and INFO. Review the 2.2.4 sex assignment warning before comparing historical results.

Run additive single-variant step 2 in Java with [quantitative traits](regenie-qt.md) or [case-control outcomes](regenie-bt.md). Supply PLINK BED hard calls, the fitted covariates and matching leave-one-chromosome-out (LOCO) predictions. Java does not train a new step-1 predictor or require an installed REGENIE runtime for this test. The [original program adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) supports step 1 and additional input formats.

**Before analysis**, check the genome build, FAM sex, allele order and prediction scale. Use the correct reference version for the study. Male non-PAR calls in BED must be coded as 0 or 2. Supplying 0 or 1 as haploid counts would change both allele frequencies and the association test. Do not silently recode a male heterozygote.

## Run the test

The [validation procedure](#repeat-the-comparison) creates `check/synthetic` with mixed autosome and X hard calls and fixed example predictions. Replace these with matched cohort files. The examples use BIM A2 as reference, count A1 and require a minor allele count (MAC) of at least 5.

```sh
java -jar omicsmatic.jar regenie-tools --method qt-java --genotypes check/synthetic/example --phenotype-columns QT --phenotypes check/synthetic/phenotypes.txt --covariates check/synthetic/covar.txt --covariate-columns AGE --loco check/synthetic/QT.loco --genome-build b38 --x-profile 4.1.3 --allele-order last --min-mac 5 --out example-qt
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes check/synthetic/example --phenotype-columns BT --phenotypes check/synthetic/phenotypes.txt --covariates check/synthetic/covar.txt --covariate-columns AGE --loco check/synthetic/BT.loco --genome-build b38 --x-profile 4.1.3 --sex-specific female --allele-order last --min-mac 5 --out example-bt
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes check/synthetic/example --phenotype-columns BT --phenotypes check/synthetic/phenotypes.txt --covariates check/synthetic/covar.txt --covariate-columns AGE --loco check/synthetic/BT.loco --genome-build b38 --x-profile 4.1.3 --allele-order last --min-mac 5 --correction firth-approx --approx-carriers true --p-threshold 0.5 --out example-corrected
```

The permissive example threshold exercises both corrected and uncorrected paths. Use the original analysis plan in real data.

* **Cohort selection.** `--sex-specific male` or `--sex-specific female` restricts the entire test, including autosomes, before complete-case selection and covariate fitting. Supply predictions appropriate to the stratum. Do not add a constant sex covariate to a single-sex analysis. For pooled analysis omit the option and specify the fitted covariates explicitly. FAM sex alone does not add a covariate.
* **FAM codes.** Male is 1, female is 2, unknown is 0. Unknown is treated as diploid with a warning in a pooled X analysis. Both sex-specific analyses exclude unknowns except that the 2.2.4 female profile includes them with a warning. Correct malformed codes before using X.
* **Files and estimates.** Use numeric autosomes and `X`, `chrX`, `23` or `chr23` in BIM. These X labels share the same numeric LOCO row 23. Include a prediction for every eligible sample. Preserve FID and IID. For `--model`, the sealed fit fixes the input tables, build and software profile. Direct predictions use the scale in the linked trait guides.
* **Scope.** The additional options apply to single-marker BED tests. The native gene burden, variance-component and joint mask procedures remain autosomal. For imputed genotypes, see [BGEN input and INFO](regenie-bgen.md). Sex inference, X inactivation estimation and meta-analysis remain outside this step.

## How counts and dosage differ

The default `--x-profile 4.1.3` follows the [upstream BED reader](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Geno.cpp#L2442-L2532) and [counting formulas](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Geno.cpp#L3077-L3162). The profile selects chromosome and sample conventions. It does not change every algorithm or stopping rule to the historical release.

| Profile | Male single-copy range, one-based and inclusive | Dosage option |
|---|---|---|
| [2.2.4](https://github.com/rgcgithub/regenie/blob/v2.2.4/src/Geno.cpp#L2190-L2205), [3.1.1](https://github.com/rgcgithub/regenie/blob/v3.1.1/src/Geno.cpp#L2262-L2277) | All X, including pseudoautosomal regions (PAR). Recorded as LEGACY_X. | Compensated |
| 3.2.2, [3.2.5](https://github.com/rgcgithub/regenie/blob/v3.2.5/src/Geno.cpp#L2280-L2295), [4.1.3](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Regenie.cpp#L1645-L1661) | b37 positions 2,699,521–154,931,043 or b38 positions 2,781,480–155,701,382. Earlier positions use PAR1 and later positions use PAR2. | Compensated by default. Only 4.1.3 accepts `--skip-dosage-comp true`. |

For an oriented 0/1/2 call, the single-copy contribution to the counted allele total is half the call. AN counts one copy for these males and two copies for each other observed sample. MAC equals the smaller of AC and AN − AC. Missing calls contribute to neither total. Apply MAC filtering before mean imputation.

With compensation, the regression still uses the original diploid coding. Reported A1FREQ divides the sum of these dosages by twice the observed sample count. With compensation skipped, halve male single-copy dosage and use AC/AN for A1FREQ. In both modes impute the mean regression dosage per observed **person**. In mixed ploidy this mean can differ from twice A1FREQ.

## Check output and warnings

Require exit 0 and review `analysis-status.json`, `WARNINGS.md` and `manifest.yaml`. Read association estimates in `results.tsv` and filtering or correction failures in `excluded.tsv`. The X audit `x-variants.tsv` includes tested and excluded chromosome X markers, the region rule, observed and male call counts, single-copy male heterozygotes, AN, AC, MAC, A1FREQ and mean dosage. Reported N counts observed genotypes. The regression includes mean-imputed calls.

**Review every male heterozygote flagged in the audit.** The source retains a single-copy male call of 1 and counts half an allele. Check assembly, ploidy and call quality before interpretation. For approximate Firth, choose the carrier rule explicitly as described in the [binary guide](regenie-bt.md). The MAC comparison with 50 keeps fractional counts.

**SKIP3** means a required file or runtime is unavailable. Restore it if permitted. Otherwise skip dependent analyses. **FAIL2** means the analysis failed. Check sex codes, prediction keys and row 23, genome build, phenotype coding, covariate rank and variant counts. Retry with a new directory. Never substitute a score result for a failed Firth correction.

## Paper evidence

| Source | Setting and boundary of the check |
|---|---|
| [P074, aortic stenosis](https://doi.org/10.1038/s41588-025-02417-6) | [Cohort methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM1_ESM.pdf) include sex-stratified REGENIE logistic tests. Other cohorts used SAIGE. All three combined X leads in [ST3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM4_ESM.xlsx) are non-PAR. |
| [R047, UK Biobank whole-genome sequencing](https://doi.org/10.1038/s41586-025-09272-9) | [Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describe BGEN inputs and sex, age, centre and ancestry adjustment. [Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM4_ESM.xlsx) has 683 quantitative and 127 binary X lead rows. GRCh38 classification gave 26 PAR1, 772 non-PAR and 12 PAR2. |
| [R051, X chromosome architecture](https://doi.org/10.1016/j.ajhg.2025.04.004) | FinnGen used sex-specific REGENIE 2.2.4. The later active-allele comparison doubles both non-PAR effect and SE in both sexes. That separate reporting transformation is not applied to regression output. |

**R047 S9a row 20583 needs review.** The reported −log10 P of 7.952335805 for X:88797044:C:A lies just above the Wald interval upper end of 7.952332901 when allowing half a unit in the fourth decimal of both beta and SE. Further P-value rounding could explain the difference. Preserve the published value. The other 809 rows were within their intervals. The three P074 rows lack comparable effect and SE fields.

These checks validate region assignment and published summaries. Neither P074 nor R047 establishes the exact historical REGENIE release for every cohort. No original participant-level study was refitted.

## Comparison with upstream

The [aggregate comparison](regenie-x/RESULTS.json) uses 600 synthetic participants, nonzero external predictions, reversed table order, missing genotypes, both reference allele orders, rare variants, mixed and separate sexes, PAR endpoints, an autosome and X. Across 46 runs of five [pinned releases](../../tools/literature/regenie_qt/releases.json), all 892 associations (846 X) matched marker membership, order, alleles, N and test type. All 74 exclusions were accounted for. Frequencies matched the six-significant-digit printing allowance.

**Numerical differences remain in 4.1.3 binary results.** Compared with the original printed output, 22 beta, 4 SE, 33 chi-square and 28 −log10 P values exceeded the existing printing allowance. The largest absolute differences were 0.0000151 for beta, 0.00000496 for SE, 0.0000486 for chi-square and 0.0000169 for −log10 P. Use the original release to adjudicate borderline results. The [independent SciPy checks](../../tools/literature/regenie_x/independent.py) agreed with Java to within 5.2 × 10⁻¹⁰ across 465 binary results including 11 full and 11 approximate Firth corrections. This comparison does not establish bitwise equality or general error bounds.

## Repeat the comparison

On an approved Linux x86-64 host, use [reference.py](../../tools/literature/regenie_x/reference.py) with permission to download and run the pinned executables. The script uses one thread and private temporary directories. Keep the resulting controls for the verification step.

```sh
python3 -B tools/literature/regenie_x/reference.py --allow-download --out controls
```

Save the seven source files under the names and SHA-256 pins in [verify.py](../../tools/literature/regenie_x/verify.py) in an `inputs` directory. The check used a JDK 21, Python 3.11, NumPy 1.26.4, SciPy 1.11.4, openpyxl 3.1.5 and pypdf 6.12.0. Keep the workbooks read-only. openpyxl warns about an unsupported extension when reading them.

```sh
python -B tools/literature/regenie_x/verify.py --jar omicsmatic.jar --controls controls --inputs inputs --out check
```

Read `check/checked.json` only after success. Inspect `check/differences.tsv`, `check/studies/study-audit.tsv` and the per-run variant tables to evaluate the discrepancies. These comparison dependencies are optional for ordinary Java testing.
