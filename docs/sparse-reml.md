# Estimate quantitative-trait heritability from relatives

`sparse-reml` fits variance components from a sparse genomic relationship matrix (GRM). It runs in Java. Use `--model AAE` for the main quantitative model in [Wainschtein et al., R038, Methods, equations 3–4](https://www.nature.com/articles/s41586-025-09720-6) or `--model AME` for the paper’s height, educational attainment and fluid intelligence analyses. The paper used separate liability-scale methodology for binary traits. This command accepts quantitative traits only.

## Fit one trait

```sh
java -jar omicsmatic-0.4.1.jar sparse-reml \
  --grm relatives --pheno height.phen --covar adjustment.cov \
  --model AME --algorithm ML --threshold paper --out height-fit
```

Prepare whitespace-delimited text files without headers. Set the sample definition, phenotype transformation and adjustment variables before fitting. Keep one trait per phenotype file.

| File | Columns and requirements |
|---|---|
| `relatives.grm.id` | Family ID and individual ID (IID), in GRM index order. Each IID must be unique across families. |
| `relatives.grm.sp` | Zero-based row index, zero-based column index and numeric relationship. Include a positive diagonal for every sample and store each unordered pair at most once. Either triangle is accepted. |
| `height.phen` | Family ID, IID and one finite phenotype. |
| `adjustment.cov` | Family ID, IID and one or more numeric adjustment variables. Encode categories as indicators and omit the intercept. Without `--covar` the fitted fixed effect is the intercept alone. |

IDs match by exact IID text. Preserve leading zeros consistently and investigate any warning about family IDs. An absent IID or a row with `NA` in the phenotype or any covariate leaves that individual out. Convert missing-value codes such as `-9` to `NA` first. Numeric codes are treated as observations. Individuals with complete data and only a diagonal remain in the model. At least one qualifying pair must remain.

**Check the analysis settings.** The paper describes maximum likelihood and relationships strictly above 0.05. These are the CLI defaults. The [authors’ R function](https://github.com/loic-yengo/REML-with-sparse-relationship-matrices/blob/2522816042f5938ab0ce7c6c4d850a3ff2b91152/sparseREML_v0.6_toshare.R) defaults to average-information restricted maximum likelihood and includes pairs at exactly 0.05. To match those defaults use `--algorithm AI-REML --threshold source`. Both policies exclude off-diagonal values at or above 2. A relationship removed before creating the input cannot be recovered here.

## Choose the covariance model

For each pair let g denote the retained relationship. All models include additive covariance proportional to g and an independent residual on the diagonal. The second component below is evaluated entry by entry. Entries omitted from the sparse matrix contribute zero.

| Model | Additional covariance term | Denominator of additive heritability |
|---|---|---|
| AAE | Nonadditive coefficient times g². This term may also capture shared environments correlated with relatedness. | Additive + nonadditive + residual |
| AME | Assortative-mating coefficient times g log(g) / log(0.5). This term vanishes on a unit diagonal. | Additive + residual |
| AE | None | Additive + residual |
| ACE | Shared-environment coefficient for each positive retained entry including the diagonal | Additive + shared + residual |

The implementation separates the sparse graph into connected families and factors each block independently. All participants contribute to one fixed-effect fit. Dense storage within blocks grows with the sum of squared component sizes. Check the largest connected component before processing a densely linked cohort. The implementation requires positive-definite fitted covariance and full-rank fixed effects. It uses one initial EM step, followed by the R function’s ML scoring rule or average-information REML. ML uses the same elementwise inner product of inverse-covariance times derivative matrices as the source, which matters for noncommuting matrices.

## Inspect the fit

- `results.tsv` reports sample and pair counts, convergence, likelihood, AIC, BIC, phenotypic variance and additive heritability with delta-method standard error. Likelihood omits constants as in the source. Keep likelihood comparisons within the same analysis method, cohort and trait, with the same fixed effects for REML.
- `components.tsv` contains unconstrained estimates, standard errors and inclusion in the denominator. Fractions follow the source’s reported components. The residual and AME mating term have no reported fraction. `covariance.tsv` is the sampling covariance of component estimates.
- `fixed.tsv` gives the intercept and covariate coefficients in file order. `history.tsv` records each pre-update likelihood and component vector. As in the R source, estimates include the final update, while information, log likelihood and fixed effects use the final evaluated step.
- By default the absolute likelihood change must fall below `1e-6` within 50 iterations. Change `--tolerance` and `--max-iterations` only after checking identifiability.

**Warnings require review.** Inspect `WARNINGS.md` and the manifest for exclusions, exact-cutoff pairs and negative estimates. Negative components remain visible, and the additive fraction can fall outside [0, 1]. Reassess relatedness, sample size and covariance model before interpreting such a fit.

**SKIP3** indicates an absent file. Restore the named input or leave the run skipped. **FAIL2** indicates invalid input, a singular design, an invalid covariance or failure to converge. Check the zero-based triangle, complete-case sample, covariate rank, relationship diversity and model. Correct the issue before retrying into a new directory.

## Reproduce the comparison

Obtain the unmodified `Example.R` and `sparseREML_v0.6_toshare.R` files from the [pinned authors’ repository](https://github.com/loic-yengo/REML-with-sparse-relationship-matrices/tree/2522816042f5938ab0ce7c6c4d850a3ff2b91152) and save them in one directory with original LF line endings. The [checker](literature/sparse-reml/verify.py) verifies both SHA-256 hashes before running [the reference comparisons](literature/sparse-reml/reference.R). Use Java, Python 3.10 or newer, and Rscript with Matrix and MASS on PATH. These R dependencies are only needed for verification.

```sh
python -B docs/literature/sparse-reml/verify.py /path/to/originals build/cli/omicsmatic-0.4.1.jar
```

The authors’ example uses 100,000 simulated sibling pairs, the ACE model and ML. Additive heritability was 0.676144 (SE 0.064271). The other 16 fits use four models, two algorithms and both threshold rules with 9,462 complete observations, trios, singletons, shuffled tables, missing values and non-unit diagonals. The strict and inclusive thresholds retained 6,947 and 7,144 pairs respectively. Across 984 numeric comparisons including iteration histories, the largest absolute difference in additive heritability was under 2.2 × 10⁻¹⁴. See [comparison.json](literature/sparse-reml/comparison.json) for individual results. The checks use simulations. The original UK Biobank cohort estimates were not reproduced.
