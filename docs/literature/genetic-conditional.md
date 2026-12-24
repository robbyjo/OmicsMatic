# Conditional genetic regression from summary statistics

Use `genomicsem-tools conditional` to compare two related genetic predictors, decompose the variation in one after adjusting for the other, or estimate associations with the residual component. Java reads prepared covariance matrices. No R installation, licensed runtime or individual-level data is required for this command.

**Choose the statistic before interpreting an adjusted association.** The joint regression coefficient, the correlation with a residual component and the partial correlation answer different questions. This command reports all three. The associations do not establish causal effects.

## Run a checked example

From the repository root, use a packaged JAR and the [three-trait example](../../tools/literature/genomicsem_workflow/fixtures/regression3/).

```sh
java -jar build/cli/omicsmatic-0.4.1.jar genomicsem-tools conditional --first T1 --second T2 --covariance tools/literature/genomicsem_workflow/fixtures/regression3/S.tsv --sampling tools/literature/genomicsem_workflow/fixtures/regression3/V.tsv --out joint
```

In `joint/estimates.tsv`, filter to `statistic=beta` and `target=T3`. Holding T2 constant, the estimated standardized coefficient for T1 is 0.292170 (SE 0.023884). Holding T1 constant, the coefficient for T2 is 0.501308 (SE 0.023910). Use the `beta_difference` row for their paired contrast. Its SE incorporates covariance between the estimates.

To explore a correlation matrix without sampling covariance, set `--point-only true` in place of `--sampling V.tsv`. All uncertainty columns are then `NA`. Two traits alone produce 14 rows for the predictor pair. The command adds 23 rows for each additional trait used separately as an outcome.

## Prepare the inputs

Supply full, unquoted UTF-8 TSV matrices. Use a literal `id` header followed by column names and repeat the same labels in order down the first column. Use unique trait names without colons, surrounding whitespace, quotes, control characters or the reserved value `NA`.

* S is a symmetric positive semidefinite genetic covariance matrix with 2 to 24 positive diagonal entries. For example, use compatible LD score regression output with consistent ancestry, trait signs and scales. Raw heritability and covariance contrasts require the corresponding raw scales.
* V contains the **joint sampling covariance of the unique elements of S**. For traits A, B, C the labels are `A:A A:B A:C B:B B:C C:C`, in that order on both axes. This is the upper triangle by row, including diagonals. Keep all sampling cross-terms. A table of standard errors alone cannot supply these entries.
* Match V to the scale and ordering of S. Reordering S requires permuting both axes of V by the corresponding pair labels. If transforming S to correlations, propagate uncertainty or explicitly use fixed scales. Do not combine a raw V with a correlation matrix.
* The analysis accepts singular positive semidefinite V and performs no smoothing or imputation. The scaled matrix checks allow roundoff of 10⁻¹⁰. The predictor pair must have 1 − r² above 10⁻¹². Estimates can be unstable well before that boundary.

### Independent panels

When related studies report different outcomes with the same two predictors, supply a separate S and matching V per panel. This avoids assigning any values to unpublished cross-outcome covariances. Paths are relative to the panel file or absolute. An example `panels.tsv` for point estimates follows.

```tsv
panel	covariance	sampling
first	study1.tsv	NA
second	study2.tsv	NA
```

```sh
java -jar build/cli/omicsmatic-0.4.1.jar genomicsem-tools conditional --first A --second B --panels panels.tsv --point-only true --out panels
```

Use unique panel labels. To request inference, supply the path to V in every sampling cell and omit `--point-only true`. The output gains a leading `panel` column. Each panel is fitted separately. No cross-panel contrast or assumption of sample independence is made.

## Read the estimates

For a row with `trait=A`, `other=B` and `target=T`, write r = cor(A,B), x = cor(A,T), y = cor(B,T), d = 1 − r². Let s denote genetic standard deviation. The reverse order swaps A and B. Pair-only rows use `target=NA`. Differences are first minus second in the command's order.

| Statistic | Interpretation |
| --- | --- |
| `predictor_rg`, `variance_difference` | r and Var(A) − Var(B) |
| `adjustment_loading`, `shared_loading`, `residual_loading` | Cholesky loadings sB, r × sA and sA × √d. The adjustment trait loads positively on the first factor. |
| `standardized_residual_loading`, `residual_fraction`, `residual_variance` | √d, d and d × Var(A) |
| `rg`, `rg_difference` | x and x − y |
| `beta`, `slope` | Standardized joint coefficient (x − ry)/d and the raw coefficient beta × sT/sA |
| `beta_fixed_scale` | Same point estimate as beta. The SE treats the ratio sA/sT as fixed when transforming the raw slope. |
| `beta_difference` | Difference of standardized coefficients, propagating scale uncertainty |
| `residual_rg` | Correlation of T with the residual of A after adjusting for B, (x − ry)/√d |
| `partial_rg` | Correlation after residualizing both A and T on B, (x − ry)/√(d × (1 − y²)) |
| `shared_covariance`, `residual_covariance` | Cov(A,B) × Cov(B,T)/Var(B) and the remainder of Cov(A,T) |
| `shared_fraction`, `unique_fraction` | Signed components divided by Cov(A,T). Inspect the components themselves when the total is small. |
| `outcome_residual_variance` | Variance left in T after jointly fitting A and B |

Analytic derivatives g with respect to packed S give SE = √(gᵀVg). Except for the fixed-scale row, scale terms vary with S. Columns `z`, `p`, `lower`, `upper` are a Wald statistic against zero, a two-sided unadjusted normal P value and the endpoints of an untruncated 95% interval. **Specify the testing family and correct for multiplicity.** Wald approximations can be unreliable near boundaries and are inappropriate for testing a variance component on its boundary.

**Check stderr, `analysis-status.json` and `WARNINGS.md` before using the table.** Zero total covariance makes signed fractions undefined. Exhausted target residual variation makes the partial correlation undefined. Zero and numerically unresolved standard errors suppress Wald inference. Inspect S, V and the trait ordering. Missing prerequisites cause `SKIP3` (exit 3). Restore the named file. Invalid data cause `FAIL2` (exit 2). Fix the matrix or options and retry in a new output directory. A failed batch publishes no partial result table.

## What the paper checks show

* [P125, age at depression onset](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695632/) reports genetic correlations in S8 and standardized coefficients in S9. With predictor correlation 0.577 and 22 separate three-trait matrices, the largest absolute difference across 44 coefficients is 0.001089 for late-onset MDD and longevity. Inverting the two normal equations leaves a common predictor correlation interval of 0.576500 to 0.576793 at the reported S8 precision. Rounding is a possible explanation.
* [P140, fields of study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) uses educational attainment as the adjustment trait in the [authors’ model](https://github.com/rosacheesman/Fields_genetics/blob/7827a342759add6d4eaa9afb73246c1a0db63640/meta/5_gwas_by_sub.sh#L99-L112). We compared Table 8 pre-adjustment correlations with Table 7 standardized loadings across ten fields. The maximum absolute differences are 0.0000484 for shared and 0.0000552 for residual loadings. This checks the decomposition only. SNP-level GWAS by subtraction requires additional inputs and estimation.
* **[R022, neurodevelopmental conditions](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/) has an unresolved discrepancy.** Under the single-matrix residual model, the two directions of Table S4 imply different education–cognition correlations (0.680243 and 0.683441). Conservative four-decimal rounding intervals do not overlap. Cross-predictions differ from the reported residual correlations by +0.002137 and −0.002768. Obtain the original joint matrices, filters and fitting choices before drawing conclusions. The [authors’ separate covariance decomposition](https://github.com/QinqinHuang/NDC_polygenic/blob/ac418268b564f4e7be73a20df4587dac3df6bc19/1_3_rgen_external_traits_with_NDC_conditioning_on_EA_GenomicSEM_mediation.R#L112-L129) also motivates reporting both covariance components.

These workbook checks use point estimates only. They do not reproduce study SEs or whole papers. For factor models, constrained fits and prepared SNP workflows see the [original GenomicSEM adapter](../GENOMICSEM_WORKFLOW.md). Its [standardized refit](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/R/usermodel.R#L374-L433) motivates the fixed-scale comparison. Java does not emulate upstream smoothing or special handling of zero entries. See also [genetic parallel analysis](genetic-parallel.md).

## Verify the package

See [results and input checksums](genetic-conditional/RESULTS.json) and the [verifier](../../tools/literature/genetic_conditional/verify.py). The verifier requires Python 3 with openpyxl and base R. If these dependencies are unavailable and installation is prohibited, skip the optional verification and record the missing runtime. Native execution remains available.

Save the four original files using the names and URLs under `inputs` in the results. The script checks the SHA-256 of each file before reading it. It uses five repository fixtures and a public four-trait example in two orders. A separate base R implementation solves the models and differentiates them numerically with complex steps. It checks 397 output rows, including all 2,382 numeric fields, then evaluates the three supplementary workbooks and seven failure or skip cases.

```sh
python -B tools/literature/genetic_conditional/verify.py --jar build/cli/omicsmatic-0.4.1.jar --inputs originals --out verification
```
