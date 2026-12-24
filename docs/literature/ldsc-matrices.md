# Genetic correlations and comparisons from multivariate LDSC

Use the raw `S.tsv` and `V.tsv` from [multivariate LD score regression](multivariate-ldsc.md) directly. All commands below run in Java. R is needed only for the independent comparison script.

**Before running inference, check that S and V come from the same fit.** Verify the trait definitions, allele orientation, ancestry, liability or observed scale, marker sets and jackknife block boundaries. Matching labels alone cannot establish this. Never construct V by putting squared standard errors on a diagonal. If the original joint sampling covariance is missing, skip the affected tests. Exploratory factor analysis can still use S when the matrix meets its own assumptions.

## Try the four-trait example

From the repository root, use the committed synthetic matrices in [nonperfect4](../../tools/literature/genomicsem_workflow/fixtures/nonperfect4/S.tsv) and its [matching V](../../tools/literature/genomicsem_workflow/fixtures/nonperfect4/V.tsv). Save the following UTF-8 tab-separated file as `contrasts.tsv`.

```tsv
ID	LEFT	RIGHT
contrast1	T1:T2	T1:T3
contrast2	T1:T2	T3:T4
```

```sh
java -jar build/cli/omicsmatic-0.4.1.jar ldsc-tools correlations --covariance tools/literature/genomicsem_workflow/fixtures/nonperfect4/S.tsv --sampling tools/literature/genomicsem_workflow/fixtures/nonperfect4/V.tsv --contrasts contrasts.tsv --out associations
```

Read `associations/correlations.tsv`. For T1 and T2 the correlation is 0.478407. The standard error is 0.016383 when both heritabilities vary and 0.015543 when their fitted values are held fixed. In `differences.tsv`, the first contrast is −0.010018 with SE 0.022454 and two-sided P 0.655488. The second compares disjoint pairs, which can also have dependent estimates.

Omit `--contrasts` for correlations alone. Each contrast needs a unique ID and two different pair labels in S order. The signed difference is LEFT minus RIGHT. To find the exact pair names, check the `pair` column of a run without contrasts.

### Matrix order and interpretation

Supply square, unquoted UTF-8 TSV matrices with `id` in the first cell. Row labels must match column labels in order. Use distinct, unpadded trait names without quotes, colons, control characters or the reserved value `NA`. S holds genetic variances and covariances. V holds their sampling covariances. For A, B, C the V axes are A:A, A:B, A:C, B:B, B:C, C:C. Reordering S requires remapping both V axes.

* `R.tsv` contains the correlations with unit diagonal. The calculation requires 2–24 traits, positive variances and symmetric positive semidefinite S and V. It never smooths the matrices.
* `V_rg.tsv` is the sampling covariance of **distinct correlations only**. For A, B, C its axes are A:B, A:C, B:C. Keep this file separate from the full V and the fixed-scale V_Stand used by other commands.
* `correlations.tsv` and optional `differences.tsv` give first-order standard errors, Wald Z statistics, unadjusted two-sided P values, negative base-10 log P and unclipped 95% intervals. Use the log column when P rounds to zero. Correct for multiple testing across the intended family before interpreting results.

For correlation r between i and j, the derivative with respect to the single off-diagonal covariance is 1 / √(Sii Sjj). The two diagonal derivatives are −r / (2 Sii) and −r / (2 Sjj). Stacking the derivatives gives J. The calculation uses W = J V Jᵀ and contrast variance Waa + Wbb − 2 Wab. The `fixed_scale_se` column retains just the off-diagonal derivative for comparison. Existing multivariate LDSC outputs are unchanged.

**Check weak heritabilities and boundary estimates.** First-order intervals can extend beyond the possible range. Avoid Wald interpretation near zero heritability or perfect correlation. Zero or numerically unresolved SE gives `NA` tests and intervals. Cancellation at up to 64 floating-point spacings of the total absolute contribution is treated as unresolved. The software reports a warning for these cases.

## Use the same inputs for study-specific comparisons

The [inference command](ldsc-inference.md) reads 2–30 traits in matrix mode. Use the files from one analysis in `joint/`. The mappings below use synthetic trait names. Assign roles only after checking what each trait measures.

For a [P131](https://doi.org/10.1038/s41588-026-02735-3) screen, save `screen.tsv`. Include every candidate, always with the same target.

```tsv
ID	TRAIT	TARGET
one	T1	T2
two	T3	T2
three	T4	T2
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p131 --covariance joint/S.tsv --sampling joint/V.tsv --mapping screen.tsv --complete true --out screen
```

Each rule uses the candidate heritability divided by its sampling SE, then tests the genetic **covariance** with the target. Apply Z > 7 and Z > 4 separately, with their own Bonferroni denominators. For the original supplementary table use the reported Z and covariance P values via `--input`. Rounding can change selection.

For a [P140](https://doi.org/10.1038/s41588-025-02391-z) style comparison save `ratios.tsv`. Pair each adjusted estimate with the corresponding baseline from the same joint model.

```tsv
ID	FAMILY	ADJUSTED	BASE
one	A	T1	T2
two	A	T3	T4
```

```sh
java -jar omicsmatic.jar ldsc-tools inference --profile p140-delta --covariance joint/S.tsv --sampling joint/V.tsv --mapping ratios.tsv --out ratios
```

The command propagates the covariance of the two heritabilities, V[adjusted:adjusted, base:base]. It tests the adjusted-to-baseline ratio against one. Check the baseline for instability. Default scalar adjustment leaves P unchanged. Use `--adjustment bh-computed --complete true` only for complete families. To analyze directly fitted ratios and their fitted SEs use `--profile p140 --input`.

Examine `prepared.tsv` for the extracted estimates and `decisions.tsv` for the decisions and reasons. Replay with `--input prepared.tsv` and the same profile and options, omitting all three matrix arguments. The two screen profiles warn about indefinite S and retain the raw estimates. Both require a valid sampling covariance. Review each SKIP row.

## Connect to factor analysis

```sh
java -jar omicsmatic.jar r-stats factor --input joint/S.tsv --factors 1 --rotation none --out one-factor
```

[Exploratory factor analysis](factor-gwas.md) accepts both the LDSC `id` header and the original `trait` header. It standardizes S internally. For positive definite `S_Stand.tsv` use that file directly. Do not infer a common sample size from multiple GWAS. Without a justified N the model test statistic and P are `NA`.

* [P035](https://doi.org/10.1038/s41586-025-09820-3) explored two through five factors with promax and varimax on even chromosomes. Preserve the chromosome split for confirmatory analysis.
* [P125](https://doi.org/10.1038/s41588-025-02396-8) compared earlier and later onset depression across external traits. Use paired contrasts for marginal correlations. For mutually adjusted associations see [conditional genetic regression](genetic-conditional.md).
* [P150](https://doi.org/10.1038/s41588-024-01933-1) examined one to three factors with promax. See the [published-example check](factor-gwas.md) and [parallel analysis](genomicsem-parallel.md). The rounded figure cannot supply the original joint sampling matrix.

## Diagnostics and validation

**Missing files or a missing completeness declaration skip the dependent analysis (exit 3).** Supply the indicated inputs. Confirm completeness only after verifying the roster. **Invalid options, mismatched labels and invalid matrices fail (exit 2).** Check the message, `analysis-status.json` and `WARNINGS.md`, then retry in a fresh output directory. For the optional checks below, skip the comparison if R or the example is unavailable and installation is disallowed.

[Recorded comparisons](ldsc-matrices/RESULTS.json) include a synthetic 5,000-marker LDSC run, two fixed examples and a separate [public genomicPCA example](https://github.com/AnnaFurtjes/genomicPCA/tree/87b3d2e3948d0fca43bd98116b7bbf6e43bf3253). The [verifier](../../tools/literature/ldsc_matrices/verify.py) specifies the exact example URL and digest. It uses [base R](../../tools/literature/ldsc_matrices/compare.R) for complex-step derivatives and a one-factor maximum-likelihood comparison. Across four examples, 33 correlations, 150 contrasts and all 333 entries of their correlation sampling covariance matrices were checked. This validates the operations. Replaying the five papers requires the original unrounded study inputs and analysis specifications.

```sh
python -B tools/literature/ldsc_matrices/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --risk risk_taking_stand.RData --out new-check
python -B tools/literature/ldsc_matrices/studies.py --source article-xml
```

Save the five article versions linked in the results as `P035.xml`, `P125.xml`, `P131.xml`, `P140.xml` and `P150.xml` in `article-xml`. The [article checker](../../tools/literature/ldsc_matrices/studies.py) verifies hashes, identifiers and the relevant methods passages.
