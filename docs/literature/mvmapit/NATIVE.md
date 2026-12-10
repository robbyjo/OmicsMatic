# Univariate marginal epistasis with mvMAPIT

`mvmapit univariate` estimates the interaction variance attributable to a focal genotype across its interactions with the remaining genotypes. It implements the single-phenotype moment model and three tests from mvMAPIT 2.0.3. The P242 study used univariate MAPIT for a comparison restricted to selected loci and a random subsample of 10,000 UK Biobank participants. Its genome-wide estimates used SME. The article leaves the mvMAPIT release and test unspecified. [Reference R interface](https://github.com/lcrawlab/mvMAPIT/blob/12052dbbe113934da978cf34d6abb9067aacf120/R/MAPIT.R) · [C++ single-trait implementation](https://github.com/lcrawlab/mvMAPIT/blob/12052dbbe113934da978cf34d6abb9067aacf120/src/MAPIT.cpp)

```text
omicsmatic mvmapit univariate --genotypes genotypes.tsv --phenotypes traits.tsv --trait height --covariates age,PC1 --variants focus.txt --test hybrid --threshold 0.05 --accuracy 1e-8 --out height-mapit
```

Use a new output directory. The Java operation runs locally. For the original R package, see `mvmapit univariate-original --help`.

## Input

| File | Required columns and conventions |
| --- | --- |
| `--genotypes` | UTF-8 TSV. The first header is `variant`, followed by unique sample IDs. Each following row gives one unique variant ID and a finite numeric genotype per sample. Allele counts or dosages may be used. |
| `--phenotypes` | UTF-8 TSV. The first header is `sample`. Name one varying numeric trait with `--trait` and optional numeric, full-rank adjustment columns with `--covariates`. Supply one row for every genotyped sample. Sample matching uses IDs and accepts reordered rows. Complete or resolve missing values before the analysis. |
| `--variants` | Optional list of unique focal IDs, one per line without a header. The default tests every variable genotype and reports any selected constants. The full genotype matrix supplies the background in both cases. |

## Model and tests

The command drops constant variants from the background and standardizes every variable genotype across samples using its mean and sample standard deviation. For focal standardized genotype vector (x) and (p) variable rows, the background matrix (K) is the sum of the other standardized genotype outer products divided by (p-1). The interaction kernel equals (K) multiplied elementwise by the outer product of (x). The fixed-effects projection removes the intercept, selected covariates and focal genotype from both kernels and the phenotype.

Three moment equations estimate the signed interaction, background and residual variance components. Each response is the phenotype quadratic form in the corresponding projected kernel, and each design entry is the trace of a product of two kernels. The interaction proportion `pve` divides the estimated interaction component by the sum of all three. The method retains estimates outside the usual variance or proportion range. [Moment equations](https://github.com/lcrawlab/mvMAPIT/blob/12052dbbe113934da978cf34d6abb9067aacf120/src/mqs/mqs.cpp)

| `--test` | Reported P value |
| --- | --- |
| `normal` (default) | Two-sided normal tail based on the signed estimate divided by its moment-based standard error. A negative estimated sampling variance leaves this P value undefined. |
| `davies` | Fit the background and residual components under the null. Use the positive-eigenvalue part of their fitted covariance to form the signed chi-square mixture. Davies AS 155 evaluates the tail with a limit of one million integration terms. The reported two-sided P value doubles the smaller tail. |
| `hybrid` | Recalibrate finite normal P values at or below `--threshold` (default 0.05) using the Davies test. Each row records the method used. An undefined screening P remains undefined. |

`--accuracy` controls Davies integration and defaults to 1e-8. A failed integration attempts the R package's saddlepoint approximation. The output labels every fallback and retains an undefined result when the saddlepoint also fails. [Null spectrum](https://github.com/lcrawlab/mvMAPIT/blob/12052dbbe113934da978cf34d6abb9067aacf120/src/mapit/davies.cpp) · [R tail calculations](https://github.com/lcrawlab/mvMAPIT/blob/12052dbbe113934da978cf34d6abb9067aacf120/R/mapit_pvalues.R)

## Reading results and warnings

`results.tsv` has one row per selected variant in genotype-file order. `interaction_variance`, `background_variance`, `residual_variance` and `pve` describe the moment fit. `variance_of_estimate`, `normal_se`, `normal_z` and `normal_p` describe the normal test. `p_value`, `method` and `status` give the selected test result. The original 2.0.3 public R function exposed P and PVE. The Java output also exposes intermediate moments. Undefined numeric values appear as `NA`. Signed infinite ratios appear as `Inf` or `-Inf`.

- **FAIL2** means the inputs cannot support the requested analysis. Supply a varying trait, at least two variable genotype rows, a full-rank adjustment design, and enough aligned samples. A constant nonzero trait can produce finite artifacts in the original R computation. The Java operation rejects it before fitting.
- **CONSTANT_VARIANT**, **FOCAL_COLLINEAR_WITH_COVARIATES** and **SINGULAR_KERNEL_MOMENTS** identify untestable focal variants. Check variant variation, redundant profiles, covariates and sample size. Each affected focal variant retains its ID and status. Numerical rank is checked after scaling the three-kernel moment matrix. A focal genotype fully explained by the fixed covariates also lacks a test.
- **NEGATIVE_NORMAL_VARIANCE**, **UNDEFINED_NORMAL_TEST** and **ZERO_STANDARD_ERROR** preserve problematic normal inference. Inspect the signed fit and the estimated sampling variance. A separately requested Davies test evaluates the null mixture even when a normal approximation is undefined.
- **DAVIES_EIGENSOLVER_RETRY** means the initial symmetric eigensolver failed to converge. The pure Java JDistlib Jacobi solver converged on the same symmetric matrix. The reported P still uses Davies AS 155.
- **DAVIES_FALLBACK** identifies a saddlepoint P value. **MIXTURE_TAIL_UNREPORTABLE**, **SINGULAR_NULL_MOMENTS**, **ZERO_NULL_SPECTRUM** or **EIGENDECOMPOSITION_FAILED** record why the requested mixture test could not report a P value.

The run manifest records input hashes, variant counts, settings and outcomes. Read `WARNINGS.md` whenever present, including when every selected variant is unreportable. Dense sample kernels require memory proportional to sample count squared plus the input genotype matrix. Eigenvalue calculations require cubic time in sample count per recalibrated variant. The command checks available JVM heap before allocating the dense model. Restricting focal IDs reduces the number of fits while retaining the original background. The native interface supports a single quantitative trait with fixed covariates. Additional covariance components and multivariate models use different moment systems.
