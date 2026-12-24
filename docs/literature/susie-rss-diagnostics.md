# Check signed LD against GWAS summary statistics

Use `susie-tools rss-diagnostic` before fine-mapping a locus. It runs in Java without R. A larger fitted `s` can indicate a mismatch between the Z scores and the linkage disequilibrium (LD) matrix. Inspect the evidence at individual variants before changing anything. For credible sets, [fit an RSS model in Java](susie-rss-fit.md) or use the [original R workflow](../vignettes/susie-tools.md).

**Verify effect alleles, genome build, ancestry, sample size and phenotype first.** Identical IDs alone cannot establish agreement. A mismatched reference, different sample sets, imputation or unmodeled effects can also produce unusual residuals. No command here flips alleles or excludes variants.

For summary results across cohorts, [construct a signed LD matrix](meta-ld.md) using an explicit reference sample list and stratum weights. Keep the sample size used by the diagnostic separate from those weights.

## Prepare one locus

Use 2 to 5,000 variants in a single order. Supply UTF-8 tab-separated files with the exact column names below. Text inputs can have a `.gz` suffix.

* Give `variant_id` and `z` or give `variant_id`, `beta` and a positive `standard_error`. In the latter case the score is the ratio. IDs must be unique. An optional final `prior_weight` column must be nonnegative with a positive finite total. The null diagnostic ignores it.
* In `ld.tsv`, put `variant_id` and then all the IDs in the header. Start each row with that variant's ID. Both axes must follow the summary order. Use finite signed correlations, a unit diagonal and a symmetric square matrix. The tolerance for symmetry is 1e-12. Small asymmetric differences use the lower triangle. Verify any all-positive input carefully. Squaring r loses essential information.
* Alternatively use a [PLINK 2 signed dosage matrix](plink-dosage.md) in full square little-endian double precision. Keep its `.unphased.vcor1.bin.vars` companion with one ID per line in the same order. Resolve incomplete correlations upstream.
* Supply a sample size greater than one. With finite n, the adjusted score is `z * sqrt((n-1)/(z²+n-2))`. Use `--sample-size not-provided` only if the large-sample, small-effect approximation is appropriate. An `NA` score fails unless you request `--missing-z zero`, which retains `NA` in `input_z` and computes with zero.

## Run and review

Use a fresh output directory per command. Replace the example sizes with the actual sample size. These two commands give the same diagnosis when their LD inputs are identical.

```text
java -jar omicsmatic.jar susie-tools rss-diagnostic --variants variants.tsv --ld ld.tsv --sample-size 500 --out diagnostics --no-config --no-log
java -jar omicsmatic.jar susie-tools rss-diagnostic --variants variants.tsv --ld panel.unphased.vcor1.bin --ld-format plink2 --sample-size 500 --out binary --no-config --no-log
```

**Read `WARNINGS.md` and `analysis-status.json` first.** Review `manifest.yaml` for provenance. `diagnostic.tsv` records the minimum eigenvalue, rank and fitted `s`. The default `null-mle` estimates s in the null covariance `(1-s)R + sI`. Eigenvalues below `--r-tol 1e-8` are treated as zero in the diagnostic. With s equal to zero, zero eigenvalues have zero reciprocal. Investigate warnings for an indefinite matrix or reduced rank before interpretation.

In `variants.tsv`, compare the adjusted `z` to the conditional mean given the other variants. `z_std_diff` is their difference divided by the conditional standard deviation. Inspect the scatter plot in `diagnostic.svg` and the fitted scale mixture in `mixture.tsv`. Two flags answer different questions.

| Flag | Calculation | What to review |
| --- | --- | --- |
| `possible_switch` | `logLR > 2` and absolute adjusted Z above 2, following the susieR diagnostic | Check the original effect and counted alleles against the panel. |
| `bonferroni_outlier` | Two-sided normal p for the standardized difference strictly below `alpha / test_count` | Check the reference and the planned family of comparisons. |

The defaults are `--alpha 0.05` and one test per variant in this locus. For a larger family supply `--test-count` explicitly. The output also shows the raw and adjusted p values. For diagnosis you can provide a fixed nonnegative `--s` in place of `--method`. Following `kriging_rss`, if s exceeds one, the conditional calculation uses 0.8. Check both `s` and `s_used`.

To estimate s alone, choose `null-mle`, `null-partialmle` or `null-pseudomle`. The partial estimate depends on the null space and is zero at full rank.

```text
java -jar omicsmatic.jar susie-tools rss-diagnostic --variants variants.tsv --ld ld.tsv --sample-size 500 --operation estimate --method null-pseudomle --out estimate --no-config --no-log
```

For the one-pass operation, use matched effects and LD. Only `null-mle` is supported. This writes `regularized.tsv` using the **first** estimate and the supplied LD. The second estimate in `s_after_one_pass` is a check. Do not apply it as a second correction. A matrix that remains indefinite beyond tolerance fails.

```text
java -jar omicsmatic.jar susie-tools rss-diagnostic --variants effects.tsv --ld effects-ld.tsv --sample-size 186689 --operation regularize --out adjusted --no-config --no-log
```

**SKIP3** means an input is unavailable. Restore the missing file or skip this locus. **FAIL2** means the command, inputs or numerical fit need attention. Check the indicated row, matrix order, available Java heap and convergence warnings. Correct the problem and rerun in a new directory. Never consume partial output.

## Relationship to the papers

The [26 SuSiE entries](susie-rss-papers.tsv) retain the original use, version and evidence for each paper. Three have direct diagnostic evidence. The examples above do not reproduce any cohort results.

* [R035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12119359/) used `kriging_rss` in susieR 0.12.27 and a Bonferroni threshold at 0.05. The tail and testing family were unspecified. The two-sided normal test and per-locus default are explicit choices here.
* [R045's analysis](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/GWAS/Finemap/finemap_susie.R#L145-L219) used beta divided by standard error, n = 186,689 and a single LD update. The later weighted and unweighted fits used L = 5 and `min_abs_corr = 0.5 * (1 - initial_s)`. This command stops after the diagnostic recheck.
* [P200](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) observed s at most 0.003 across loci. This observation establishes no universal threshold. The original weighted LD and exact estimator remain unverified.

## Independent source comparisons

The [verifier](../../tools/literature/susie_rss/compare.py) invokes [R controls](../../tools/literature/susie_rss/reference.R) from the original 0.14.2, 0.12.35 and 0.12.27 source functions. It checks 3,933 variant rows in 16 cases plus all 1,600 cells and both estimates in a synthetic one-pass case. It checks both flags exactly. The absolute tolerance for s is 1e-7. Errors divided by one plus the absolute reference value must stay within 1e-6 for numerical columns or 1e-5 for logLR. This tests diagnostics independently of the full R fitting environment.

| Simulated control | Variants | Sign flag before correction | Sign flags after correction | Residual outliers before → after |
| --- | ---: | --- | ---: | --- |
| Archived example | 200 | Row 158 only | 0 | 5 → 2 |
| [susieR vignette](https://stephenslab.github.io/susieR/articles/susierss_diagnostic.html) | 1,002 | Row 808 only | 0 | 15 → 10 |

Only the control code reverses the known planted sign. The row numbers are simulation positions. The 1,001-variant in-sample control had neither type of flag. Residual outliers remained after both simulated sign corrections, illustrating why an outlier alone is insufficient evidence for an allele change.

To repeat from the repository root, obtain the [CRAN archive](https://cran.r-project.org/src/contrib/Archive/susieR/susieR_0.12.27.tar.gz) and [pinned simulation](https://raw.githubusercontent.com/stephenslab/susieR/a81642e048db32e9e5d5007279b573656daa88e8/inst/datafiles/SummaryConsistency1k.RData). The verifier checks SHA-256 before loading them. Supply executable and JAR paths and a new report path. The comparison used Python 3.11 or later, Java 21, R 4.6.1, Matrix 1.7.5, ggplot2 4.0.3, crayon 1.5.3, mixsqp 0.3.54 and irlba 2.3.7.

```text
python tools/literature/susie_rss/compare.py --java JAVA --jar JAR --rscript RSCRIPT --archive susieR_0.12.27.tar.gz --vignette SummaryConsistency1k.RData --report NEW.json
```
