# Quantitative SKAT, SKAT-O and ACAT-V with REGENIE predictions

To use [fixed five-predictor memberships](regenie-five-joint.md), choose an exact source label with --five-vc-bin in place of the numeric cutoff. Keep the complete voting directory.

Use `regenie-tools --method vc-java` for gene tests of one quantitative phenotype. Java reads existing leave-one-chromosome-out (LOCO) predictions and annotated PLINK BED hard calls on autosomes 1–22. Use [the fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) if you need step 1. No REGENIE installation is required for the Java analysis itself.

**Check the reference allele, phenotype transformation and sample alignment before testing.** `--allele-order last` designates the last BIM allele as reference and counts the first. External predictions must use matching participants, genome build, covariates and trait preprocessing. Use a sealed single-trait model for automatic file-integrity checks. See [quantitative inputs](regenie-qt.md) and [set, annotation and mask formats](regenie-burden.md).

## Select the test

Use one inclusive alternate allele frequency (AAF) threshold per run. `--vc-tests` takes a comma-separated list. All results are per mask unless you request `--combine-masks acat`.

| Option | Calculation |
| --- | --- |
| `skat` | Variance-component score test with Beta(1,25) weights on minor allele frequency |
| `skato` | SKAT-O with conditional numerical integration across eight rho values |
| `skato-acat` | Cauchy combination of those fixed-rho tests within one mask |
| `acatv` | Weighted Cauchy combination of individual column tests |
| `acato` | ACAT-V plus rho 0 and 0.999, combined with equal weights |
| `acato-full` | ACAT-V plus all eight rho values |

Omnibus requests also emit SKAT. ACATO includes ACAT-V. Combining `acato` with either SKAT-O option selects the eight-value grid. The grid is 0, 0.01, 0.04, 0.09, 0.16, 0.25, 0.5 and 0.999. A single effective column reduces all the requested tests to the same one-degree-of-freedom result.

## Examples

The [replay script](../../tools/literature/regenie_vc/verify.py) runs these commands in its temporary simulation directory. Replace the input paths with your own and use fresh output directories. The examples cover prepared [R010 masks](metabolite-masks.md), mixed single and collapsed columns, the P207 grouping pattern and a sealed fit. The cutoffs and small sample sizes are for verification.

```sh
java -jar omicsmatic.jar regenie-tools --method vc-java --genotypes example_3chr --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --vc-max-aaf 0.5 --vc-mac-thr 10 --vc-tests skat,skato,skato-acat,acatv,acato-full --out java-r010 --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method vc-java --genotypes rare --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list sets.txt --annotations annotations.txt --masks masks.txt --vc-max-aaf 0.005 --vc-mac-thr 2 --vc-tests skat,skato,skato-acat,acatv,acato-full --out java-mixed --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method vc-java --genotypes rare --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list study-sets.txt --annotations study-annotations.txt --masks study-masks.txt --vc-max-aaf 0.01 --vc-mac-thr 2 --vc-tests skato,skato-acat,acatv --combine-masks acat --out java-study --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method vc-java --genotypes example_3chr --model model --genome-build b37 --phenotype-columns Y1 --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --vc-max-aaf 0.5 --vc-mac-thr 10 --vc-tests skat,skato,skato-acat,acatv,acato-full --out java-sealed --no-config --no-log
```

## Read the outputs

- **`membership.tsv`** shows alternate allele count, AAF, flipping and inclusion for each category-matched site. Check entries marked `CARRIED_COLLAPSED` or `ELIGIBILITY_ONLY`. The upstream maximum-dosage mask can include singletons above the nominal cutoff. Such sites enter the collapsed column only if they meet its count rule. They cannot enter a separate column above the cutoff.
- **`columns.tsv`** lists each effective column, observed N, mean dosage, minor allele frequency, weight, score and variance. The `--vc-mac-thr` comparison uses alternate allele count before flipping in the checked upstream hard-call path. Sites at or below the threshold (default 10) contribute to one maximum-dosage column after minor allele orientation. Zero disables that collapse. For other sites, Java uses separate columns. A missing column value is imputed at its mean. One observed contributor suffices for a collapsed call.
- **`excluded.tsv`** reports masks without calls, with low counts or with numerical issues. `--min-mac` applies to the maximum alternate dosage across the eligible sites, using the smaller allele count. Some masks can retain ACAT-V when the conditional SKAT-O kernel fails. Review all exclusions.
- **`results.tsv`** reports the effective analysis N after imputation, test, equivalent one-degree-of-freedom chi-square and negative log10 P. There is no single estimated allelic effect, so A1FREQ, BETA and SE are NA. The raw quadratic statistic, retained eigenvalue count, method and negative log10 P for each rho appear in **`rho.tsv`**. Review numerical fallbacks in CALCULATION and METHOD. These are unadjusted association results. LIU_LOG identifies a log-scale fallback for a fixed-rho tail below ordinary floating-point range. A failed rho suppresses dependent omnibus tests. Independently completed tests remain available.
- **`gene-acat.tsv`** is optional. The Cauchy combination gives equal weight to the available masks separately for each source test. Check MASKS, MASK_COUNT and DEFINED_MASKS. A single surviving value passes through unchanged. A source test with no surviving masks contributes no row. `ADD-SKATO` combines integrated SKAT-O results across masks. `ADD-SKATO-ACAT` combines the per-mask Cauchy SKAT-O results. This distinction matters because REGENIE 4.1.3 uses the label SKATO-ACAT both within masks and in its RGC summary.

**SKIP3** means a file or required runtime is missing. Restore the named file or install the prerequisite if permitted. **FAIL2** means invalid settings, a damaged model or no testable results. Check WARNINGS.md and the inputs before retrying. Never treat missing results as evidence of no association.

## Study scope and validation

[P207, Ziyatdinov and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480795/) evaluated 73 quantitative traits. Its SKAT-O and ACAT-V comparisons used a single 1% cutoff and four nested classes. M1 contains predicted loss of function, M3 adds missense variants called damaging by all five predictors, M4 admits those called damaging by at least one, and M2 includes all missense variants. Supply reviewed categories. The simulation assigns synthetic labels and uses a count threshold of 2 to retain both kinds of column. Use [rgc-java](regenie-sbat.md) for the separate 20-score burden example, SBAT and the 4.1.3 GENE_P combination.

[P154, Clarke and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/) compared maximum-dosage burdens and SKAT with missense and predicted loss-of-function masks, including a binary-trait analysis. This quantitative path shares the weighting convention. It cannot run binary Firth analyses. Use the [original adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) where its supported settings match. The catalog records REGENIE 3.4.1 in P154 and 3.0 in P207. Neither historical cohort analysis has been replicated.

The [comparison report](regenie-vc/RESULTS.json) checks anonymous simulations against [REGENIE 4.1.3](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/SKAT.cpp), including [cross-mask combinations](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Joint_Tests.cpp). The [upstream option reference](https://rgcgithub.github.io/regenie/options/) describes supported models. The verifier checks every emitted variance-component test, identity fields, N, equivalent chi-square and log P. The numerical tolerances are 5.1e-6 relative or 1e-10 absolute for printed values. Marginal burden rows have [separate checks](regenie-burden.md).

To replay, supply Python 3.11+, Java 17+, the JAR, the original executable and the pinned simulation files checked out with LF line endings. Add `--cygwin-bin C:/cygwin64/bin` when required. If installation is unavailable, skip the comparison.

```sh
python -B tools/literature/regenie_vc/verify.py --jar omicsmatic.jar --regenie /path/to/regenie
```
