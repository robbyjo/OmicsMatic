# Adjust quantitative traits for family relationships

`family-fit` derives autosomal kinship from parent IDs and fits a Gaussian linear mixed model in Java. Use it to produce standardized conditional residuals before a separate association analysis. No R installation or network access is needed for these commands.

**Choose the age model deliberately.** The [P173 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/#sec2.7) describes age and age squared. The [authors’ R code](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L187-L205) writes `age + age^2`. In [R formula syntax](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/formula.html), that expands to just one age column.

* `--profile source` is the default. It fits an intercept, age and the indicator for sex 2.
* `--profile methods` adds the arithmetic square of age, equivalent to `I(age^2)` in R.
* Both profiles default to maximum likelihood. Choose `--method reml` separately for restricted maximum likelihood. To compare the two age models, hold the fitting method and all inputs fixed.

## Run

Use a new output directory each time. Replace `omicsmatic.jar` with the executable JAR.

```sh
java -jar omicsmatic.jar family-fit --pedigree pedigree.tsv --out relatives
java -jar omicsmatic.jar family-fit --pedigree pedigree.tsv --phenotypes phenotypes.tsv --exclude exclude.tsv --out six
java -jar omicsmatic.jar family-fit --pedigree pedigree.tsv --phenotypes phenotypes.tsv --exclude exclude.tsv --profile methods --out quadratic
java -jar omicsmatic.jar family-fit --pedigree pedigree.tsv --phenotypes measurements.tsv --trait height --method reml --out height
```

The first command exports both relationship scales. The next two apply the six-trait filters below. The last one fits one raw numeric outcome without body filters, manual exclusions, outlier trimming or log transformation. Specify `--trait` only when this is intended, even if the selected column is named `bmi`.

## Prepare the TSVs

Supply a header and tab-separated columns. Preserve IDs as text. Use `NA` for missing measurements or age. Use unique, whitespace-free sample identifiers.

| File | Required columns | Checks |
|---|---|---|
| Pedigree | `FID IID father mother sex` | Parent IDs refer to IIDs in the same family. Supply both parents or two zeros. Include unmeasured ancestors. Use sex 1 for a father, 2 for a mother and 0 for an unknown sex. Resolve cycles and duplicate pairs. |
| Phenotypes | `FID IID sample age` and the requested outcome columns | One row per measured person and one distinct analysis sample ID. The sample links residuals to the downstream assay. Check that the sex coding in the pedigree matches the study. |
| Optional body exclusions | `FID IID` | One row per manually reviewed exclusion. Each must match both tables. Omitting the file applies no manual exclusions. |

Two families can reuse the same IID. Participants in separate families are assumed unrelated. If relatives span multiple families, resolve the pedigree structure first. Founders are assumed unrelated and noninbred. The command handles ordinary autosomal inheritance, including inbreeding. Sex-linked inheritance, identical-twin specification and repeated measures require another model.

## Follow the six-trait workflow

The column names are case sensitive. The [authors’ preprocessing](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L41-L187) uses maternal and paternal IDs and a shared screening set for the three body measures.

1. Match phenotype rows by FID and IID. Retain pedigree-only relatives when deriving relationships.
2. For `bmi`, `body_fat` and `whr`, require all three measurements. Retain BMI from 17 through 50, body fat from 8 through 50 percent and WHR strictly below 1.5. Apply `--exclude` only to these three traits. The authors excluded four people after visual review. Supply the decisions for your own study. Only BMI is natural-log transformed.
3. For each of `Glucose`, `HDL_cholesterol` and `Total_cholesterol`, take nonmissing values and calculate the mean and sample standard deviation once. Keep values strictly within four standard deviations of that mean. Use the [blood-trait code](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L258-L351) to check units and eligibility.
4. Remove records with missing age or unknown sex before fitting. Match retained rows directly to sample IDs. Review every omission in `screening.tsv`.

## Interpret results

The [study models](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L187-L351) use twice the kinship matrix. For an ordinary parent and child, kinship K is 0.25 and the additive relationship A is 0.5. The default `--scale relationship` reports the variance multiplying A. With `--scale kinship`, the multiplier on K doubles. Fitted covariances and residuals are unchanged.

The model has one correlated random intercept per measured person. Its covariance is the family variance times A plus residual variance times the identity. Java diagonalizes the measured submatrix for each family and optimizes the profile likelihood across variance proportions including zero and one. Memory for relationship matrices grows with the sum of squared family sizes. Keep actual families intact. A single very large family may require more heap.

| Output | Use |
|---|---|
| `kinship.tsv` | Within-family upper triangles, including zeros and diagonals, in pedigree order. Cross-family entries are zero. |
| `screening.tsv` | Outcome-specific inclusion decisions. An included observation can still belong to a skipped model. |
| `summary.tsv` | Outcome, sample count, fit status, method, scale, residual variance, family variance and log likelihood. |
| `coefficients.tsv` | Fixed effects and model-based standard errors on the original age scale. |
| `residuals.tsv` | Modeled response, fixed part, predicted random effect, conditional residual and sample-standardized residual. |
| `*_res.phen` or `outcome.phen` | Space-separated phenotype files. As in the [study export](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L356-L395), the assay sample ID fills both ID fields. Check both against the downstream sample list. |

**Check warnings before analysis.** `BOUNDARY_ZERO` means the family variance estimate was zero. Review that result before proceeding. A singular design, absent variation in relatedness, a flat likelihood, or zero residual variance can make a trait unestimable. `SKIPPED` traits have no exported residuals. If every fit is skipped or input is unavailable, exit 3 means restore the files or review coverage, relationships and covariates. Exit 2 means correct the reported error and rerun in a new directory. A successful run can include skipped traits.

## Verify with public sources

Use Python 3.11 or later, R with Matrix, bdsmatrix, survival and nlme, and the two archived CRAN releases. Place the original [kinship2 1.9.6](https://cran.r-project.org/src/contrib/Archive/kinship2/kinship2_1.9.6.tar.gz) and [coxme 2.2-18.1](https://cran.r-project.org/src/contrib/Archive/coxme/coxme_2.2-18.1.tar.gz) archives in `archives`. The paper prints coxme as 2.2.18.1. Supply `--rscript PATH` and `--java PATH` if the programs are outside PATH.

```sh
python tools/literature/family-fit/compare.py --jar omicsmatic.jar --archives archives --work new-check
python tools/literature/family-fit/reported.py
```

The first check verifies both SHA-256 digests and loads the original R functions from selected source files. It uses a dense representation of the same 2K matrix for R and verifies every entry and dimension name before fitting. The source code of the packages is unchanged. Full package installation and the compiled Cox survival model are outside the comparison. If a prerequisite is unavailable, skip the reference check and restore the named dependency before claiming agreement.

The [recorded checks](family-fit/RESULTS.json) used 48 synthetic families with 312 members, including 264 measured individuals. All 2,088 ordered within-family kinship entries agreed exactly. Six ML fits used the source formula and six REML fits used the quadratic formula. Each fit was compared with both the original BFGS default and a Brent refit of the single variance ratio. The two checks cover 3,084 native conditional residuals.

| Maximum absolute difference | Default BFGS | Brent refit |
|---|---:|---:|
| Fixed effects | 0.000267 | 1.31e-8 |
| Conditional residuals | 0.001081 | 3.30e-7 |
| Standardized residuals | 0.001092 | 1.32e-7 |
| Log likelihood | 4.02e-6 | 4.55e-13 |

The largest default discrepancy occurred in the REML glucose comparison. The closer fit with the second optimizer is consistent with different numerical stopping points. The verifier checks numerical tolerances and retains the results of both comparisons.

The second check needs internet access. It reads only the first 4 KiB starting at each of six ZIP member headers in the [public study summaries](https://zenodo.org/records/13998835). All 592 complete sampled records agreed with [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/) on the reported sample counts. Those counts were 17,304 for each body trait, 17,908 for glucose, 18,225 for HDL cholesterol and 18,270 for total cholesterol. This checks aggregate counts only. No whole-archive verification, individual-level replication or downstream EWAS was performed.
