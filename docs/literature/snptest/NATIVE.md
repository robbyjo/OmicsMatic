# SNPTEST genotype-probability association in Java

`snptest newml` estimates the change in disease log odds per copy of allele B in a diploid autosomal variant. It fits a binary phenotype with covariate adjustment and can test whether the SNP effect differs between two carrier groups. Input consists of an Oxford GEN file and its sample-order-matched, two-header Oxford SAMPLE file. The Java implementation runs on the local CPU.

## Running the models

```text
java -jar omicsmatic-0.4.1.jar snptest newml --gen chr1.gen.gz --sample cohort.sample --chromosome 1 --pheno AD --covariates age,sex,PC1,PC2 --out chr1-additive
java -jar omicsmatic-0.4.1.jar snptest newml --gen chr1.gen.gz --sample cohort.sample --chromosome 1 --pheno AD --covariates age,sex,PC1,PC2 --interaction e4_interact --minimum-predictor-count 1 --exclude-samples omitted-ids.txt --out chr1-carrier
```

The commands illustrate different fits on the user's own data. P107 assigned SNPTEST 2.5.6 to EADI and Bonn and to selected EADB-TOPMed strata. EADB-TOPMed used PLINK2 for the APOE2 strata. The EADB carrier interaction used SNPTEST. Its sample set comprised ε3/ε3 noncarriers and ε3/ε4 or ε4/ε4 carriers. The authors’ released command adjusts for age, sex, genotyping center and 20 principal components. Other cohorts used their own designs and software. Cohort eligibility, preprocessing and genome-wide meta-analysis require the inputs specified by the authors. [Study](https://doi.org/10.1038/s41588-026-02713-9) · [Versioned authors’ code](https://doi.org/10.5281/zenodo.21358787) · [Cohort and covariate assignments](STUDY-COHORTS.json)

## Inputs and eligibility

- Each GEN line contains SNP ID, rsID, positive base-pair position, allele A and allele B, followed by `P(AA) P(AB) P(BB)` for each SAMPLE record. A leading chromosome produces a six-field identifier block. Five-field input requires `--chromosome`. Six-field input supports autosomes 1–22 and checks an optional chromosome argument. Gzip is selected by the `.gz` suffix.
- Begin SAMPLE with `ID_1 ID_2 missing` and their `0 0 0` type codes. Use unique ID_1 values, a type B case/control phenotype with 1 for cases and 0 for controls, and `NA` for missing phenotypes or selected covariates. Type C covariates are centered and scaled, and type D covariates use indicators relative to the lexicographically first observed level. The numeric carrier column takes 0 or 1 and enters without scaling. The native hierarchical model includes the carrier main effect once.
- Supply one ID_1 per line to `--exclude-samples`. Repeat the option to apply the union of several exclusion files, as in the EADB carrier analysis. Excluded or incomplete sample records drop out before a SNP is fitted. A genotype triplet with mass below 0.1 drops out of that variant. The retained probability triplets are conditioned on their supplied nonmissing mass. The default Oxford setting omits the optional renormalization switch. With a common sample mask, multiplying all three genotype weights for a person by the same positive constant adds a parameter-independent constant to the raw log likelihood. Absolute log likelihood values here are on the conditional scale. Numeric probabilities must be finite and within [0,1]. Values summing above 1.002 fail the input check. [Oxford input and genotype-probability conventions](https://mathgen.stats.ox.ac.uk/genetics_software/snptest/snptest_v2.5.2.html)
- Each variant requires 100 analyzed samples by default. Override this using `--min-samples`. The optional `--minimum-predictor-count` applies to the smaller expected allele count, calculated from retained normalized probabilities across all analyzed people. A positive threshold can filter a rare variant even in a large cohort. Check the input probability producer whenever partial genotype mass is common.

## Model and estimates

Let *x* denote the covariate vector with intercept, *c* the 0/1 carrier indicator, and *g* the number of B alleles (0, 1 or 2). For each person and genotype the full model uses log odds *xᵀα + gβ + gcδ*. When testing an interaction, *x* includes *c*. For that person, multiply each genotype's binary-outcome probability by its corresponding input genotype probability and sum over the three genotypes. Sum the logarithms of those mixture probabilities over people. The same genotype-eligible people enter the covariate-only, common-additive and full models at each variant. [Oxford technical details, equations 1–9](https://mathgen.stats.ox.ac.uk/genetics_software/snptest/snptest.v2.pdf)

The null uses the project's binomial GLM. The mixture optimizer evaluates the score and observed information using the posterior distribution over the three genotypes. Observed information subtracts the posterior covariance of the complete-data scores from expected complete information. A line search protects each step. Three genetic-coefficient starting values explore the possibly nonconcave observed likelihood. A sufficiently small Newton correction, a finite observed covariance and nesting checks are required for a reported fit. These checks establish a candidate finite local maximum. Different starting values and a separate optimizer remain valuable for weakly identified variants.

| Output in `results.tsv` | Interpretation |
| --- | --- |
| `n`, `cases`, `controls`, `allele_B_frequency` | Analytic sample count, outcome balance, and expected count of B divided by 2*n*. |
| `loglik_null`, `loglik_additive`, `beta_add`, `se_add`, `lrt_add`, `p_add` | Covariate-only and common-additive log likelihoods, additive log-odds estimate and standard error, and the 1-df likelihood-ratio test for a common additive effect. |
| `loglik_full`, `beta_g_ref`, `se_g_ref`, `beta_gxe`, `se_gxe`, `cov_g_gxe` | Log likelihood with interaction, SNP effect in the reference group (*c*=0), change in SNP effect for carriers, and the covariance between these two estimates. The per-B-allele effect among carriers is *β + δ*. Its variance is *Var(β) + Var(δ) + 2 Cov(β,δ)*. |
| `lrt_interaction`, `p_interaction` | Full model versus the common-additive model, 1 df. |
| `lrt_joint`, `p_joint` | Full model versus the covariate-only model, 2 df. |
| `status` | `OK` for fitted models. Other values identify filters, nonidentifiability or convergence failure. A failed interaction can leave valid additive estimates. |

All three p-values use upper tails of the indicated chi-square distributions. Standard errors use the inverse observed information. Reportable joint inference needs a finite positive-definite covariance. The `newml-original` operation writes the original software's own association table and log, with its own design, column definitions, diagnostics and numerical conventions. [Original runtime](ORIGINAL.md)

The regularity check uses the expected Fisher design at each reduced model. At the covariate-only fit, the new score columns are proportional to the expected B dosage and its carrier interaction. At the fitted common-additive model, the genotype-specific Bernoulli curvatures weight the derivative for the interaction. A column-pivoted QR checks these columns alongside the nuisance design. Different probability triplets can have the same dosage for every person. In that setting a mixture likelihood can have equally good opposite genetic slopes, so a finite local Hessian alone cannot justify a signed estimate or the usual chi-square calibration. The Java command reports `NONREGULAR_NULL_DOSAGE_RANK` with the affected model. Full-model estimates and tests require regularity at both their reduced models. An estimable common additive result is retained if this check fails for the joint or interaction model.

## Warnings and recovery

Check `WARNINGS.md`, `sample-qc.tsv` and the status column before using estimates. The sample audit records low-mass omissions, retained partial-mass records and case/control counts in each carrier group. Fewer than five observations in an outcome cell triggers a warning about asymptotic inference. An empty outcome class, unvarying genotype distribution, collinear design, separation or failure to find a finite identified solution can make estimates unavailable. Review genotype coding, carrier coding, sample exclusions and per-stratum counts. Preserve these rows and their `NA` values when reporting the number of tested variants.

A missing input produces exit 3, an input error produces exit 2, and valid input with individual unreportable variants produces a status for each row. Use a fresh output directory when rerunning. The manifest records input hashes, design columns, sample exclusions, genotype-mass counts and per-status variant totals.

The package was also checked against published P107 summary data and an independent probability-mixture analysis. [Public GWAS summary comparisons](PUBLIC-SUMMARIES.md) · [Independent probability and interaction controls](PROBABILITY.md)
