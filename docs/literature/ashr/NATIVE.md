# Native ashr commands

`ashr fit` uses a Gaussian sampling model for measured effect estimates and their standard errors. Every row participates in one shared empirical-Bayes fit unless its estimate is missing or its standard error is zero, missing or infinite. Run separate commands for biologically or statistically distinct groups. The default is the ashr 2.2-63 symmetric uniform scale mixture with its point mass at zero and null-biased prior. [ashr source](https://github.com/cran/ashr/tree/4a2b36250ed24dbbc56fc4e9364146a1f9ee80b9) · [mixsqp source](https://github.com/cran/mixsqp/tree/0.3-54)

Each UTF-8 tab-delimited effects file has a unique `id`, a signed `betahat` and its `sebetahat` on the same scale. The readers accept gzip files with a `.gz` extension. Use independent output directories.

```shell
java -jar omicsmatic.jar ashr fit --input effects.tsv --out fit --ci-level 0.95
java -jar omicsmatic.jar ashr fit --input deseq2-effects.tsv --family normal --method shrink --out log-fold-change
java -jar omicsmatic.jar ashr posterior --input effects.tsv --prior-file fit/fitted-prior.tsv --out reapplied --responsibilities true
```

The fit supports normal, uniform, halfuniform and either one-sided uniform family. `--method shrink` removes the point mass and uses a flat mixture-weight prior. `--method fdr` adds the point mass and defaults to `--nullweight 10`. `--mode` controls the center. `--mixsd` supplies distinct, positive comma-separated Gaussian standard deviations or uniform half-widths. Otherwise the algorithm derives the scale range from the estimates and standard errors and spaces the scales by `--gridmult` (default √2). Mixture fitting includes EM initialization, active-set quadratic updates, and a check for improving directions involving components assigned zero weight. Fitting requires memory proportional to the number of observations times the number of components. `ashr original` provides the upstream fitting algorithms and additional distributions. [Adapter and supported options](ADAPTER.md)

For a fixed prior, supply `component`, `weight` and either `mean`, `sd` for Gaussian components or `a`, `b` for uniform components. Equal bounds or zero standard deviation define a point mass. Weights must be nonnegative and sum to one. `fitted-prior.tsv` can be passed directly to another run. `--pi-thresh` defaults to 1e-10 for posterior summaries. The optional component responsibilities reflect the full fitted prior.

`results.tsv` preserves the observation order. It includes both sign probabilities, local false-sign and false-discovery rates, their ranked running means (s-value and q-value), posterior mean and posterior SD. `likelihood.tsv` reports the marginal log likelihood and the log likelihood ratio against the zero-effect null. `--ci-level` adds equal-tail credible bounds. `--responsibilities true` adds a wide table of component weights.

**Missing-data behavior affects interpretation.** Excluded observations receive the fitted-prior moments. The original algorithm uses its inclusive prior CDF at zero for their negative probability, including prior mass at zero. Their summaries can look decisive despite the absence of a usable estimate. Original likelihoods are undefined when an input used in those totals is missing. The component-weight table reproduces the original matrix filling order for multiple missing observations, including the resulting nonunit rows. Interpret weights only for observations with usable effects and standard errors. Java can report credible bounds on eligible rows while marking excluded positive-variance rows missing. The original interval helper can fail the entire interval request on such a table.

**When a fit stops**, check the effect scale, standard errors and width grid in the message. If the iteration limit was reached, increase `--max-iterations` and rerun in a new directory. Use the original R adapter when original-runtime behavior is required. [Packaged numerical comparisons](NATIVE-COMPARISON.json) · [Study-specific validation](PAPERS.md)

## Comparison with the original R package

The packaged Java implementation was compared with ashr 2.2-63 in 24 matched analyses, covering 62,510 row comparisons across repeated profiles. These included the original simulated vignettes, one-sided and fixed priors, missing and zero standard errors, and two analyses of measured fruit-fly RNA-seq gene effects. Every compared interval endpoint matched at the precision returned by the software. With the source-fitted prior held fixed, the maximum absolute discrepancy across all observation-level summary fields was below 1e-12. [Per-profile measurements](NATIVE-COMPARISON.json)

In the DESeq2 normal-shrinkage fit over 14,599 Pasilla genes, 12,359 had usable effects and 2,240 received prior summaries. The largest absolute differences from a fresh upstream fit were 2.39e-7 for posterior mean, 1.18e-7 for posterior SD, and 6.92e-8 for probability of a positive effect. The largest difference in the rank-based s-value was 5.36e-5. The source and Java optimizers can stop at slightly different solutions. Applying the source prior in Java separates that fitting difference from posterior computation. [Benchmarks](NATIVE-COMPARISON.json) · [Original optimizer comparison](ORIGINAL-OPTIMIZER.json)
