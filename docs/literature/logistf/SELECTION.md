# Selecting gene–environment interactions in Java

Use `logistf select` for one variant, one outcome and one common set of independent observations. This is the term-selection stage of [Namba et al., Nature, R040](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/). [Extended Data Fig. 1c](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_Fig6_ESM.jpg) shows where to stop. Variant screening, Cauchy aggregation, multiple-testing correction and association discovery are separate analyses.

**Prepare the design first.** Use numeric columns, one row per observation and a tab-separated header. Compute products after applying the intended coding and scaling. Include genotype, all environment main effects and adjustment covariates in `--fixed`. Include just the candidate product columns in `--interactions`. The command adds the intercept. It cannot infer main effects or verify the biological meaning of a supplied product. Reconcile missingness and sample IDs before fitting. A missing or nonfinite design value stops the analysis. Unlisted columns are ignored.

The worked examples below use the controls generated at the end of this guide. G is a simulated genotype, A to C are environments and GA to GC are their products with G. The default response name is outcome. Use `--response NAME` to change it. The input may be gzipped.

```sh
java -jar omicsmatic.jar logistf select --input controls/firth_1-input.tsv --fixed G,A,B,C --interactions GA,GB,GC --out binary --no-config --no-log
java -jar omicsmatic.jar logistf select --family linear --input controls/linear_2-input.tsv --fixed G,A,B,C --interactions GA,GB,GC --out quantitative --no-config --no-log
```

The binary example retains GA, stops at GC and leaves GB untested. The quantitative example retains GA and GB, then stops at GC. Use a new output directory each time.

## Reading a run

1. `backward.tsv` records every candidate at every elimination step, with its coefficient, standard error, statistic, P value and removal flag. The model starts with all candidates. Fixed terms stay throughout. The least important candidate drops at each step until none remain. An exact statistic tie drops the first remaining candidate in the supplied order.
2. `selection.tsv` reverses that elimination order. Each likelihood-ratio test conditions on the fixed terms and already retained interactions. Only P strictly below `--alpha` (default 0.05) adds a term. The first failure is marked `stop`. Remaining terms are `not_tested` with NA statistics. An empty selected set is valid.
3. `coefficients.tsv` reports a fresh fit using the retained terms, including the intercept and fixed effects. Check model size and sample count in `manifest.yaml`. Selection P values and final standard errors do not account for searching across models. Validate the selected model independently.

For **binary** outcomes supply both 0 and 1. The backward statistic is the squared Wald ratio with inverse ordinary Fisher information at the Firth estimate, consistent with the original 1.24 controls. The forward test constrains the candidate coefficient to zero in the same enlarged design, keeping the full Jeffreys penalty. Subtracting the separately penalized log likelihoods of two differently sized designs would change that penalty. The existing [fit-original comparison](../../../tools/literature/logistf/verify_original.R) targets a different release, 1.26.1, whose standard errors can differ. The Java path computes upper tails directly, preserving small probabilities where 1 minus the CDF rounds to zero.

For **quantitative** outcomes the linear model uses column-scaled QR. Both directions use the Gaussian maximum-likelihood ratio. Dropping one term increases residual sum of squares by its squared t statistic times the full-model residual variance. This gives `n * log1p(t² / (n − p))` with p including the intercept. Independent R comparisons refit every reduced model. Both families use the chi-square upper tail with one degree of freedom. The paper does not specify tie handling, numerical tolerances or every likelihood convention. These choices are explicit here.

**If analysis is unavailable**, read stderr, `WARNINGS.md` and `analysis-status.json`. Exit 3 means a required file is missing. Restore it and retry. Exit 2 means the command or analysis failed. Check outcome coding, sample size, duplicate names, missing values, scaling and rank. A perfect linear fit has no usable residual variance. Resolve failures before rerunning in a new directory. The command withholds partial tables on failure. Java selection needs no R installation.

## What the public study data establish

The [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) records the selected terms. [The audit](R040-RESULTS.json) uses Table S3 to classify diseases and checks contiguous ranks in S6. The 36 BBJ1 and 64 UKB1 discoveries contain 240 ranked terms, mean 2.4 and range 1–7. Seven disease discoveries contain 15 terms. Of all 240 terms, **24 have a separate single-environment P value at or above 0.05**. Filtering that column alone would miss them. Replication has 105 ranked terms, with no ranks for 49 signals. The three exact binary sentinels shared with S20 agree on combined P value and ordered terms. Two other same-locus comparisons use different variants.

These are checks on released tables. Re-estimating the study models requires authorized matched genotypes, phenotypes, environmental variables and covariates. For example, the authors used 20 genetic PCs and array in UKB, ten PCs in other cohorts, additional age and sex terms, and outcome-specific adjustments. Consult the paper and S4 for the appropriate coding. The variant-level threshold of 5 × 10⁻⁸ belongs to screening and differs from the add-back threshold.

## Reproducing the checks

Run from the repository root with a JAR named `omicsmatic.jar`, Python 3.9+ and an unmodified workbook saved as `R040.xlsx`. The workbook check validates the file hash before parsing. The numerical checks require the archived [CRAN logistf 1.24 source](https://cran.r-project.org/src/contrib/Archive/logistf/logistf_1.24.tar.gz) and its dependencies mice, mgcv and formula.tools in an eligible R installation. If unavailable, skip the original comparison and retain its status as unverified. Do not substitute another release.

```sh
python3 -B tools/literature/logistf_selection/audit.py R040.xlsx audit.json
mkdir controls
(cd controls && Rscript --vanilla ../tools/literature/logistf_selection/reference.R)
python3 -B tools/literature/logistf_selection/verify.py --jar omicsmatic.jar --controls controls --out comparison
```

For R 4.6.2 on Linux the original source failed to load because dchdc was unavailable. We linked three unmodified [Netlib LINPACK routines](https://www.netlib.org/linpack/) privately. To reproduce, download the files below into an empty scratch directory and verify SHA-256 before compiling. Use one thread. This requires a Fortran compiler, R development tools and BLAS.

| File | SHA-256 |
| --- | --- |
| logistf_1.24.tar.gz | `6561d311fe21b789954cb33c008b86abdd6509b2a2900385dd6046163679d96b` |
| dchdc.f | `ae9700cf5e5ff152d68b91756882ca3270e718411cfd71d2a97a15bee7a000f5` |
| dpodi.f | `15858a6997de3dec68b0a2322ad1ba37193d6fbabf9ed9de3d79a8442f11b52a` |
| dpofa.f | `629f3c05d58845f42f88b39af7dbbda5b46a52eed0b32108d1990c8141898f62` |

```sh
mkdir lib
gfortran -O2 -fPIC -c dpodi.f dpofa.f dchdc.f
export R_LIBS="$PWD/lib"
PKG_LIBS="$PWD/dpodi.o $PWD/dpofa.o $PWD/dchdc.o -lblas" R CMD INSTALL --no-docs --no-help --no-html --no-multiarch --no-byte-compile --library="$R_LIBS" logistf_1.24.tar.gz
```

Return to the repository root with R_LIBS still set before generating controls. The nine comparisons cover zero through three retained terms per family and one public `datasets::esoph` control (975 observations from grouped counts, ordinal age as a statistical predictor). No biobank records enter the controls. All 54 backward rows, 27 ordered decisions and 57 final coefficients matched the R controls within the verifier tolerances. Maximum absolute differences were below 2.33 × 10⁻⁸ for Firth Wald statistics, 6.86 × 10⁻⁹ for Firth P values, 3.87 × 10⁻¹² for Firth likelihood ratios and 8 × 10⁻¹³ across linear quantities. These bounds describe the tested controls only.
