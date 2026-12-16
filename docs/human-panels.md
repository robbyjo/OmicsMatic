# Human GWAS and metabolite studies

See [ukbnmr](literature/human-panels/UKBNMR.md) for metabolite processing, [HyPrColoc](literature/human-panels/HYPRCOLOC.md) for colocalization and [LocusZoom](literature/human-panels/LOCUSZOOM.md) for regional plots. Replace `omicsmatic.jar` with your executable package.

**SKIP3 means the analysis was skipped.** Restore the input or install the named dependency where permitted. If you lack permission, leave the analysis skipped. **FAIL2 means the analysis failed.** Check the error, fix the input or runtime and rerun in a fresh directory. Read `WARNINGS.md` even after a successful run.

## Test genotype-dependent variation

[R040 supplementary methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf), PDF page 39, describe the OSCA Brown–Forsythe test and bgenie deviation regression. Use one row per participant per marker. Enter 0, 1 or 2 copies of the same allele. Each analysis needs at least two observations of each genotype. Check sparse group warnings. Use `--id` to reject duplicate participant IDs within each stratum.

```text
java -jar omicsmatic.jar study-stats vqtl --input trait.tsv --genotype copies --outcome y --id sample --by marker --adjust age,sex --out variance
```

With `--adjust`, Java first regresses the outcome on an intercept and numeric covariates within each stratum. Omit this option for pre-adjusted outcomes. Both tests use absolute deviations from the median within each genotype. The first uses a one-way ANOVA with 2 and n−3 degrees of freedom. The second regresses deviations on allele count and uses a two-sided t test with n−2 degrees of freedom. Review group sizes and medians in `genotypes.tsv`. [OSCA methods](https://yanglab.westlake.edu.cn/software/osca/) · [Deviation regression paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7820920/)

Independent R models provided the controls. OSCA’s fast methylation scan in P173 and the original OSCA and bgenie biobank runs remain outside this validation.

## Pool two independent studies

R040 used mixmeta for interaction and marginal effects separately. Align alleles, exposure scales and effect units before pooling. Include each contrast-defining column in `--by`. Each group requires two different cohort IDs.

```text
java -jar omicsmatic.jar study-stats pair-meta --input estimates.tsv --id cohort --effect beta --se se --by variant,trait,term --out pooled
```

The two rows give inverse-variance fixed and random-effects estimates, 95% normal intervals and the heterogeneity test. With two studies the only residual contrast is the difference in effects. Its variance equals the two sampling variances plus twice the between-study variance. The restricted maximum likelihood estimate of the latter is half the difference between the squared contrast and the sum of sampling variances, bounded below at zero. This uses [mixmeta 1.2.0](https://github.com/cran/mixmeta/tree/474aab8730e90b46a12fef0e806b9952dd7d7421)’s default REML choice. The paper does not specify every fitting option. With only two estimates heterogeneity is poorly determined. Overlapping cohorts require methods that account for dependence.

## Use correlated instruments

[R042](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) included MR-PCA in its sensitivity analysis. Use one harmonized region per run. The input columns are `variant`, `beta_x`, `beta_y` and `se_y`. Supply a square, signed LD correlation matrix with the same IDs in the same order on both axes. The first column contains row IDs. Check the effect allele, frequency filter, regional definition, LD reference and instrument assumptions first.

```text
java -jar omicsmatic.jar study-stats mr-pca --input aligned.tsv --ld signed.tsv --out pca
```

Following the [authors’ MR-PCA reference](https://github.com/adriaan-vd-graaf/mrlink2/blob/94e50561fb6b96dab21a8e1dee10e6779d523348/other_mr_methods_reference/mr_methods.R), the method scales both axes of LD by the exposure effect divided by the outcome standard error, centers the columns and retains components until explained variance exceeds 99%. The fixed-effect estimate uses the outcome covariance projected into that space. Inspect `components.tsv` and `results.tsv`. All supplied variants enter PCA. This command does not perform LD pruning, harmonization or the separate MR-link-2 analysis.

## Compare with R

Download the two public reference files in [methods.json](../tools/literature/human_panels/methods.json) to a directory named `sources`, keeping the listed filenames. Verify both hashes before installing mixmeta 1.2.0 from its source archive in a permitted R library. The [checker](../tools/literature/human_panels/model_check.py) requires Python 3.10 or later, Java and Rscript. It verifies file hashes and runs the [reference script](../tools/literature/human_panels/check_models.R) with a fixed seed.

```text
python tools/literature/human_panels/model_check.py --jar omicsmatic.jar --sources sources --out controls
```

The 290 numerical checks cover 12 simulated markers with and without adjustment, 12 pairs of cohort estimates and ten LD matrices. These exercise the methods independently of individual biobank data. A matching calculation cannot establish that the study’s original cohort, covariates or LD reference were reproduced.
