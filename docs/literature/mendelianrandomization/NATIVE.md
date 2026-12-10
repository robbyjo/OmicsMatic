# Native MendelianRandomization estimates

Use `mendelian-randomization ivw` to estimate a univariable causal slope from harmonized genetic associations. Use `egger` to estimate a slope and pleiotropy intercept. P135 reported both methods for forearm fracture and named R package 0.7.0. P177’s released simulations call `mr_input` and `mr_ivw` for the IVW comparison. P239 used correlated cis-protein instruments for IVW. P189's deposited primary script uses TwoSampleMR. [P135](https://doi.org/10.1038/s41588-023-01527-3) · [P177 simulator](https://github.com/hhoulei/TEMR_Simul/tree/b4cccda71ff1d2848184473cfdb2394e8d1dcbf9) · [P239](https://doi.org/10.1016/j.ajhg.2025.06.014) · [Published package methods](https://cran.r-project.org/package=MendelianRandomization)

```sh
java -jar omicsmatic.jar mendelian-randomization ivw \
  --input fracture.tsv --model random --out fracture-ivw

java -jar omicsmatic.jar mendelian-randomization ivw \
  --input cis-protein.tsv --ld signed-correlation.tsv --out cis-ivw

java -jar omicsmatic.jar mendelian-randomization egger \
  --input fracture.tsv --out fracture-egger
```

## Input and alignment

Each TSV row represents one instrument. Include unique `variant_id`, `beta_exposure`, `se_exposure`, `beta_outcome` and `se_outcome`. Supply both `effect_allele` and `other_allele` when known. Effects must be finite and standard errors positive. Orient both associations and the LD reference to the same effect allele before calling the command. Allele columns record that orientation. The estimator receives the supplied associations directly.

The optional LD TSV contains signed Pearson correlations. Its header is `variant_id` followed by one column per variant. Each row starts with its variant ID. The reader aligns rows and columns by identifier and checks that all IDs occur exactly once on each axis. Supply a symmetric positive-definite matrix with unit diagonal. When reversing an allele, negate its exposure and outcome coefficients and the off-diagonal entries in its corresponding LD row and column. An unsigned r² matrix loses the signs needed for this operation.

## Recorded statistics

* IVW fits a weighted regression through the origin. Independent instruments use inverse squared outcome standard errors. With LD, generalized least squares uses the covariance matrix obtained by multiplying each correlation by the two outcome standard errors. The reported effect is per unit of genetically predicted exposure in the outcome summary’s native units. For a log-odds outcome, exponentiate the slope and interval to report odds ratios.
* The IVW model `default` resolves to fixed for at most three variants and multiplicative random for four or more. The output records the chosen model, effect, standard error, interval, P value, untruncated residual standard error (RSE), Cochran Q and its upper-tail P value. A random-effects standard error takes the fixed-effects standard error times the larger of one and the RSE. The input sample supplies the associations; the model has one residual degree of freedom fewer than the number of variants.
* The reported F statistic is the mean squared exposure Z for independent instruments. With LD it is the quadratic form of the exposure Z vector against inverse LD, divided by the instrument count. Modern package versions report this statistic. Version 0.7.0 has no F-statistic result slot. The native output includes the calculation for either data source.
* `--distribution t-dist` requests Student-t IVW inference with K−1 degrees of freedom. For a single independent variant, the package reports a Wald ratio with a normal P value even when t inference is requested. Its t interval is undefined. The independent singleton RSE is one and heterogeneity is undefined.
* Ordinary MR-Egger orients instruments to positive exposure effects, changes the outcome signs accordingly and, for correlated instruments, flips both LD axes. It fits an intercept and slope with K−2 residual degrees of freedom and reports the package’s normal P values, confidence limits, RSE and heterogeneity. For independent instruments the package dilution diagnostic uses the outcome-SE-scaled absolute exposure association and its matching precision weight. Correlated Egger leaves this diagnostic undefined. A source P value can round to zero when its calculation subtracts a rounded normal cumulative probability from one.

## Numerical qualification

The packaged CLI was checked against 183 runs across the authentic 0.7.0, 0.9.0 and 0.10.0 R packages. Each release supplied 61 cases using measured lipid/coronary heart disease and calcium/fasting glucose associations, instrument subsets and controlled recodings. All 1,986 checked fields in 204 result rows agreed, including 168 undefined values. The largest absolute difference divided by one plus the magnitude of the R value was 2.55 × 10⁻¹⁵. The six correlated calcium variants gave a default IVW slope of 2.244615 and standard error of 0.643196 in all three releases and Java. [Case-level comparisons and input hashes](NATIVE-COMPARISON.json)

## Warnings and original R operations

A marginal exposure F below 10 triggers a weak-instrument warning. Examine the number of instruments flagged and assess sensitivity to uncertain exposure associations. An individual zero exposure estimate can contribute to an identified multi-instrument IVW regression. An all-zero exposure vector gives no slope. Native Egger requires at least three variants with nonzero exposure effects and variation in their magnitudes. For zero exposure effects, use `egger-original` to observe the R edition’s handling. Weak or collinear designs can prevent estimation. Review SNP selection, effect-allele orientation, precision and LD before retrying.

A zero outcome vector in independent weighted regression gives an undefined source standard error. The result includes the zero slope, its residual information and undefined inference. For nearly exact data, the original R QR fit and native arithmetic can differ in a residual at floating-point precision. Use the original operation when that distinction matters. Check `WARNINGS.md` and `analysis-status.json` in every output bundle. Missing input returns **SKIP3**. Invalid inputs or unsupported native options return **FAIL2** with the reported cause. Use a fresh directory for the next attempt.

The native operations support simple first-order weights and ordinary unpenalized estimators. The original adapter offers simple, weighted and penalized medians and independent-instrument multivariable methods. P135 Table 21 accounted for LD in its joint height/BMI models except weighted median. The correlated multivariable operation remains pending. Reproducing the published coefficients also requires the study instruments, their signed LD and outlier selections. For robust IVW or delta weighting outside the adapter interface, call the installed package’s `mr_ivw` function from R with the matching arguments. [Original operations and installation](ORIGINAL.md) · [Package and entry-point checks](BUILD.json)
