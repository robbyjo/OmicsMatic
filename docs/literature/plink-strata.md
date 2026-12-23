# Additive PLINK association tests in Java

Run one quantitative or binary trait against an autosomal PLINK BED set. Use `--engine native` explicitly. It runs locally with no PLINK installation. Use the existing `plink1` or `plink2` engine for a comparison in the original program. See [imputed dosage analysis](plink-dosage.md) for probabilistic genotypes.

**Check the samples and allele direction first.** The effect counts copies of BIM A1, even when A1 is the major allele in a stratum. Compare with PLINK 2 using [the omit-ref modifier](https://www.cog-genomics.org/plink/2.0/assoc) on the same BED files or align effects before comparing. The FAM phenotype and sex never determine the outcome or strata. Select independent samples and complete ancestry, imputation and variant QC before running. The regression assumes independent observations.

## Study designs

* [P224, Appendix A](https://pmc.ncbi.nlm.nih.gov/articles/PMC12416758/) describes separate MVP sleep GWASs by sex, adjusted for age and ten genetic PCs. For each trait, compare the base model with another adding BMI and BMI². Supply a verified group field. Run each phenotype separately and select the appropriate outcome type. The first example tests the quantitative version of that design.
* [R039, iPSYCH](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) used logistic regression with ten PCs. The second example uses disjoint, predefined groups. When a control sample also belongs to another contrast, prepare a separate eligible fileset for each comparison. A single stratum column cannot represent overlapping controls.
* [P150, KoGES](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) used logistic regression with Firth fallback, sex, age and ten PCs. The third example uses that design. The fourth forces Firth with one covariate as a numerical check.

These examples use synthetic hard calls. They do not reproduce cohort sampling, individual phenotypes, imputation, historical software versions or study results.

## Prepare the files

Supply a SNP-major BED, BIM and FAM with a common prefix. Use one unique variant ID per row, chromosomes 1 through 22 and two distinct uppercase DNA alleles. In the UTF-8 tab-separated cohort file include every FAM pair exactly once, in any row order. Header order is strict.

1. Start with `fid`, `iid` and `phenotype`. Numeric binary outcomes require an explicit `--binary-coding 0/1` or `1/2`. The higher code denotes a case. Linear models always treat numeric values as quantitative.
2. If using `--stratify group`, put the `group` column next. Use simple labels with no spaces and no missing values. Omit this option and column for a pooled fit.
3. Append numeric covariates in the order declared by `--covariates`. Use `none` for an intercept and genotype alone. Encode categorical predictors beforehand and omit one reference level. Do not include an intercept.
4. With `--adjust-quadratic bmi`, append one raw BMI column. Java adds the linear and squared terms to the second panel. Omit BMI from the base list.

Only the literal `NA` marks missing values. Recode any numeric missing sentinel first. With `--missing exclude` a missing BMI removes that person only from the adjusted panel. With `--missing error` any missing outcome or predictor stops the run. Missing genotypes are always removed separately for each variant.

## Run the examples

Substitute the path to the built JAR for `omicsmatic.jar`. Each output directory must be new. The [comparison program](../../tools/literature/plink_strata/verify.py) creates all four input tables from the [bundled simulations](../../src/test/resources/regenie/provenance.json) and runs these commands in its work directory.

```text
java -jar omicsmatic.jar plink-tools --task glm --engine native --bfile test --cohort linear.tsv --genome-build GRCh38 --covariates age,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --missing exclude --model linear --stratify group --adjust-quadratic bmi --out linear
java -jar omicsmatic.jar plink-tools --task glm --engine native --bfile test --cohort logistic.tsv --genome-build GRCh38 --covariates pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --missing exclude --model logistic --binary-coding 0/1 --stratify group --out logistic
java -jar omicsmatic.jar plink-tools --task glm --engine native --bfile test --cohort firth-fallback.tsv --genome-build GRCh38 --covariates sex,age,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --missing exclude --model firth-fallback --binary-coding 0/1 --out firth-fallback
java -jar omicsmatic.jar plink-tools --task glm --engine native --bfile test --cohort firth.tsv --genome-build GRCh38 --covariates age --missing exclude --model firth --binary-coding 0/1 --out firth
```

## Interpret output

* `panels.tsv` shows the sample and covariate counts for each group and model. Review exclusions before comparing estimates between panels.
* `results.tsv` reports one additive test per usable combination with the observed sample and A1 counts. Linear fits use the full model residual variance and a two-sided Student t test with residual degrees of freedom. Binary effects and standard errors are on the log odds scale. Exponentiate the coefficient for the odds ratio. Binary tests use two-sided Wald z statistics. Read `neg_log10_p` if a tail probability underflows. P values are unadjusted.
* `fit` gives the method actually used. With `firth-fallback`, a successful ordinary fit is labelled `logistic`. A separated, unstable or nonconverged ordinary fit triggers a penalized attempt. Explicit `firth` fits every eligible variant with the Jeffreys penalty. The PLINK-specific standard error uses [leverage-adjusted weights](https://github.com/chrchang/plink-ng/blob/205b4c7723068df1492a22477380c8a3299e6221/2.0/plink2_glm_logistic.cc#L3085). This differs from the ordinary inverse information at the penalized fit.
* `manifest.yaml` records the requested options and file hashes. The Java solver checks numerical rank and convergence. PLINK's correlation, VIF and iteration thresholds can yield different exclusions on difficult designs. Recheck sensitive results using the target version.

**Warnings and recovery.** Check the exit status, standard error, `analysis-status.json` and any `WARNINGS.md`. On a partial success (exit 0), review `issues.tsv` for withheld tests. Check variation, rank, group sizes and both outcome classes after genotype exclusions. Never interpret an omitted row as a null effect. If every test fails or the inputs are invalid, exit 2 publishes no estimates. Exit 3 indicates a missing input. Correct the named condition and rerun to a new directory. The comparison script also returns 3 when its JAR or original executable is missing. Install the original only where permitted or skip that comparison.

The native run supports up to 100,000 samples, 250,000 variants, 100 million sample-by-variant cells, 64 strata, 32 covariate terms and two million tests. Lower the cell limit with `--maximum-cells`. BED is limited to 128 MiB, BIM plus FAM to 64 MiB and the cohort to 64 MiB. Lines have a 16 KiB limit. Process larger sets in variant batches. Keep the same samples, group definitions and allele order across batches.

## Reproduce the checks

Run from the checkout with Python 3 and an original PLINK 2 executable. Use a fresh path for `--work`.

```text
python tools/literature/plink_strata/verify.py --jar build/cli/omicsmatic-0.4.1.jar --plink2 /path/to/plink2 --work plink-comparison
```

To check the same four base panels with PLINK 1.9, use Python 3.10 or later and run the [independent comparison](../../tools/literature/plink_strata/verify_plink1.py). This second check covers 401 of the same successful fits and seven withheld tests. PLINK 1.9 prints fewer significant digits. Its separate absolute tolerances are 0.00051 for effects, standard errors and statistics and 0.000051 for P values.

```text
python tools/literature/plink_strata/verify_plink1.py --jar build/cli/omicsmatic-0.4.1.jar --plink1 /path/to/plink --work plink19-comparison
```

The [validation record](plink-strata/RESULTS.json) pins the program, study sources, fixtures, tolerances and per-panel discrepancies. The comparison samples every fifth marker, keeps the simulated allele order, replaces the case-only allele labels, inserts missing calls and adds a fixed marker and a case-only carrier marker. It standardizes the original program’s covariates and raises its correlation and VIF limits to include BMI and its square. Java fits the nuisance span on the observed rows. All eight panels agreed on 805 reportable tests and 11 withheld tests. The separate Java tests align archived PLINK 2 effects for both quantitative and binary outcomes and check an analytically solvable separated fit.
