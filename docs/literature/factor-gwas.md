# Exploratory factor analysis for genetic correlations

Review [seven Genomic SEM uses](genetic-parallel/study-uses.md). [Run genetic parallel analysis](genetic-parallel.md) before choosing a model. P150 used factor eigenvalues. Supply both standardized LDSC matrices and review the crossing rules.

Use `r-stats factor` for maximum-likelihood exploratory factor analysis (EFA) of a small, named trait covariance or correlation matrix. It runs in Java with no R installation. The optional validation scripts use R. This command accepts precomputed estimates. It does not estimate genetic correlations, correct for sample overlap, select the number of factors or fit a confirmatory model.

**Check the input and warnings before interpreting a model.** Use the correct population, genomic partition, allele orientation and trait definitions. Do not use the heritability estimates or standard errors from a mixed display as correlations. If a matrix fails validation, obtain the unrounded, correctly partitioned estimates. The command never smooths or drops traits to force a fit.

## Try the seven-trait example

Save this tab-separated transcription from [P150 Figure 1a](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_Fig1_HTML.jpg) as `P150.tsv`. The columns follow Supplementary Table 6. The upper triangle supplies all 21 correlations, the diagonal is one and HDL already has the study's orientation.

```tsv
trait	BMI	WC	HDL	TG	FG	T2D	HTN
BMI	1	0.901	0.413	0.345	0.302	0.549	0.354
WC	0.901	1	0.465	0.413	0.288	0.597	0.347
HDL	0.413	0.465	1	0.647	0.23	0.489	0.271
TG	0.345	0.413	0.647	1	0.192	0.524	0.267
FG	0.302	0.288	0.23	0.192	1	0.646	0.221
T2D	0.549	0.597	0.489	0.524	0.646	1	0.433
HTN	0.354	0.347	0.271	0.267	0.221	0.433	1
```

Replace `omicsmatic.jar` with the current executable JAR. Use a new output directory for each fit. Only the first example follows P150's rotation. The last two illustrate sensitivity to rotation on the same input.

```sh
java -jar omicsmatic.jar r-stats factor --input P150.tsv --factors 1,2,3 --rotation promax --out oblique
java -jar omicsmatic.jar r-stats factor --input P150.tsv --factors 2,3 --rotation varimax --out orthogonal
java -jar omicsmatic.jar r-stats factor --input P150.tsv --factors 3 --rotation none --lower 0.005 --out unrotated
```

Start the table with `trait` or `id` followed by at least three unique trait names. Reserve `overall` for KMO. Use no surrounding whitespace or control characters. Row labels must match the column labels exactly in order. The matrix must be finite, symmetric and positive definite. Covariances require positive variances. The command standardizes to a correlation matrix and checks the requested factor counts for nonnegative residual degrees of freedom. This check alone cannot establish identifiability.

## Use LDSC estimates directly

From a [GenomicSEM LDSC run](GENOMICSEM_CATALOG_WORKFLOWS.md), supply `products/S.tsv` or, when available, `products/S_Stand.tsv`. Keep the original `id` header. The following example fits two factors to a standardized matrix with at least five traits.

```sh
java -jar omicsmatic.jar r-stats factor --input ldsc/products/S_Stand.tsv --factors 2 --rotation promax --out ldsc-efa
```

**Check the matrix before fitting.** The `id` header alone cannot identify its contents. Use only the trait covariance or correlation matrix. The sampling covariance (`V`) and intercepts (`I`) serve other purposes. This fit uses the point estimates in S alone. Omit `--observations` when the traits have different sample sizes.

## Check the run

* **Exit 3 (SKIP3)** means the input is unavailable. Restore the indicated file or skip the analysis.
* **Exit 2 (FAIL2)** means an option, matrix or model failed. Check the reported cause, including singularity, impossible counts or nonconvergence. Correct the problem and retry in a fresh directory.
* **Read `WARNINGS.md` even on success.** The uniqueness floor defaults to 0.005. A fitted value at either bound warrants review. Avoid assigning a pooled GWAS sample size to a matrix of correlations estimated in different samples. Only supply `--observations N` when a common sample size is justified and larger than the number of traits. Without it, or with zero residual degrees of freedom, the statistic and P value are `NA`.

## Read the output

`kmo.tsv` gives overall and per-trait Kaiser–Meyer–Olkin measures using the ratio of squared correlations to squared correlations plus squared partial correlations, excluding the diagonal. A zero denominator gives `NA`. `models.tsv` reports likelihood discrepancy, degrees of freedom, optional corrected chi-square tests, bound counts, iterations and the largest absolute projected gradient. The fit uses a single inverse-correlation start, bounded BFGS updates and the residual eigenvalues of the uniqueness-scaled correlation matrix. A local optimum can depend on the start. See [R's factanal documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/factanal.html) for the model assumptions.

Each `factor-k` directory contains

* `loadings.tsv` with pattern coefficients, uniqueness and its complement. A promax coefficient can exceed one.
* `phi.tsv` with correlations between the displayed factors. Varimax is orthogonal. Promax uses a fourth-power target after Kaiser-normalized varimax.
* `variance.tsv` with column sums of squares, their proportions relative to the number of traits and cumulative proportions. Correlated factors need not partition variance into independent contributions.
* `residuals.tsv` with the lower triangle, including the diagonal. The fitted matrix is the pattern times Phi times the transposed pattern plus diagonal uniquenesses. Residuals are observed minus fitted.

## Published comparisons

[P150, Nature Genetics](https://www.nature.com/articles/s41588-024-01933-1) used one to three factors with promax. The rounded example yields overall KMO 0.722684 versus 0.723436 in [Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx) and 0.73 in the text. The three-factor cumulative proportion is 70.2654% versus 70.2% in Table 6. All three column proportions exceed the paper's 15% criterion. Two uniquenesses hit the floor for two factors and one hits it for three. We compared 69 reported entries, leaving 14 suppressed coefficients unscored.

**Keep the factor axes together.** For three factors, Table 6 reports correlations −0.585, 0.494 and −0.511 for pairs 12, 13 and 23. Running the [R 4.0.5 routines](https://svn.r-project.org/R/tags/R-4-0-5/src/library/stats/R/factanal.R) under R 4.6.1 reproduced these to printed precision using the raw rotation matrix. That routine reordered and signed loadings separately. Java applies the same signs and permutation to both axes of Phi, yielding 0.58510, 0.51056 and 0.49351. Use this aligned Phi with the Java loadings. The comparison uses rounded inputs and the older source routines under a newer runtime.

[P035, Nature](https://www.nature.com/articles/s41586-025-09820-3) used two to five factors with both rotations on even chromosomes. Its [Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx) whole-genome matrix has minimum eigenvalue −0.033456. Both requests correctly fail before fitting. Table 3 independently yields 17 published assignments for 14 traits using a strictly positive loading above 0.3. TS, ADHD and ANX each load on two factors. The even-chromosome refit is pending the correct input.

## Repeat the comparisons

Use Python 3.11+ and a recent R installation with stats (tested with 4.6.1). Run from the repository root. Supply paths to the executables. The first script needs no study files. The second reads six files listed with names, source URLs, sizes and SHA-256 in [study.py](../../tools/literature/factor_gwas/study.py). Save the sources under those names in `refs`. The script verifies the hashes before sourcing the historical R code.

```sh
python -B tools/literature/factor_gwas/verify.py --java JAVA --jar JAR --rscript RSCRIPT --work synthetic
python -B tools/literature/factor_gwas/study.py --java JAVA --jar JAR --rscript RSCRIPT --refs refs --work studies
```

[verify.py](../../tools/literature/factor_gwas/verify.py) compares 13 fits with [reference.R](../../tools/literature/factor_gwas/reference.R), including rescaling, a changed lower bound and unknown sample size. It checks missing and asymmetric inputs separately. Examine `comparison.json` for the signed factor matches and errors. In `studies`, inspect `study.json`, `P150-differences.tsv`, `P150-phi.tsv` and `P035-assignments.tsv`. The expected rejection of the P035 control is part of this check.
