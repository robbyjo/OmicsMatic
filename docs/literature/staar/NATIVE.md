# Native STAAR set tests

Use `staar score-test` when a fitted null model has supplied aligned minor-allele scores and their full covariance. It calculates SKAT, burden and ACAT-V under both Beta(1,25) and Beta(1,1), with baseline and optional annotation-specific weights. The output includes all six within-family combinations, ACAT-O and STAAR-O. To start from genotypes and phenotypes, use `staar original`. [Upstream STAAR 0.9.6](https://github.com/li-lab-genetics/STAAR/blob/2f67fafec591a45e81a54eca24564b09ce90e252/R/STAAR.R)

```sh
java -jar omicsmatic.jar staar score-test --scores scores.tsv --covariance covariance.tsv --model gaussian --residual-df 89 --rare-maf 0.01 --gene GENE --mask missense --out gene-fit
java -jar omicsmatic.jar staar combine-components --components gene-fit/components.tsv --out combined
java -jar omicsmatic.jar staar correct-masks --results set-tests.tsv --out by-trait
```

The score table has `variant_id`, `score`, `maf` and `mac`. Each additional column supplies a PHRED annotation. The square covariance table has `variant_id` and a column for each variant. The command matches these names even when row and column orders differ. Supply scores and covariance for the minor allele. STAAR uses `round(2 * sample_count * MAF)` as its MAC for the collapse rule. With missing genotypes, this can differ from the post-imputation allele sum. The native command retains positive MAF strictly below the requested cutoff. The default cutoff is 0.01 and P154 used 0.001. [Original genotype handling](https://github.com/li-lab-genetics/STAAR/blob/2f67fafec591a45e81a54eca24564b09ce90e252/src/matrix_flip.cpp)

| Model | Required score and covariance |
| --- | --- |
| Unrelated Gaussian | Supply genotype cross-products with the raw null residuals. Multiply the covariate-residualized genotype cross-product by the null residual variance. Use `--residual-df` equal to the sample count minus the covariate design rank. |
| Unrelated binomial | Supply genotype cross-products with observed outcome minus fitted probability. Use the weighted genotype cross-product after projection off the covariate design. Logistic regression weights are fitted probability times one minus fitted probability. |
| Mixed model | Supply the score from the original model’s scaled residuals and the genotype cross-product with the model’s projection matrix P. |

The annotation rank is one minus ten raised to minus PHRED divided by ten. The compiled ACAT-V procedure collapses variants with MAC at most 10 into one burden component. The remaining individual variants receive a finite-sample t test in an unrelated Gaussian fit. The SKAT tail uses the original saddlepoint procedure and near-mean moment approximation. The outer CCT returns one when any component is exactly one and fails when both zero and one occur. [Compiled tests](https://github.com/li-lab-genetics/STAAR/blob/2f67fafec591a45e81a54eca24564b09ce90e252/src/STAAR_O.cpp) · [Outer CCT](https://github.com/li-lab-genetics/STAAR/blob/2f67fafec591a45e81a54eca24564b09ce90e252/R/CCT.R)

`eligibility.tsv` records every input variant. `weights.tsv` exposes the burden, SKAT and ACAT weights. `components.tsv` retains each annotation, baseline and combined test. `omnibus.tsv` gives the two omnibus and six within-family P values. `combine-components` accepts tables from both implementations. Rows that already contain combinations are excluded when recomputing the omnibus P values.

## Correcting the study masks

Supply `gene`, `mask`, `pval` and `EAC` in the results table. An optional `trait`, `Trait` or `phenotype` column separates traits. The released script drops duplicate rows, requires EAC at least 10 and applies a within-gene Bonferroni minimum. An eligible mask with a missing P makes that gene’s minimum missing. The outer adjustment uses the observed number of nonmissing gene results within each trait. `--tested-genes 19388` selects the denominator reported in the paper. Output includes the denominator and whether the adjusted P is strictly below alpha. For a published selection with a certified lower bound on EAC, `--eac-lower-bound-column NAME` requires every supplied bound to reach 10. Adjustments then refer to the selected masks and declared gene denominator. [P154](https://doi.org/10.1038/s41588-024-01919-z) · [Deposited analysis](https://doi.org/10.5281/zenodo.12742896)

**If a run skips or fails**, read the terminal and `WARNINGS.md`. For exit 3 restore the named input. For exit 2 check the named input columns, allele orientation, covariance and sample alignment, nonzero information and complete component P values. Retry with a new output path. Refitting the original UK Biobank models requires approved participant data.
