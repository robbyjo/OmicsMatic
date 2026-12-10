# Kernel SHAP with numerical predictors

`kernelshap explain` attributes the difference between a predicted outcome and its expected value over a supplied reference population. It fits the efficiency-constrained Kernel SHAP regression used by R kernelshap 0.9.1. Each feature receives a signed attribution in the units of the model output. The attributions sum to the prediction minus the background mean prediction.

P191’s notebook called `predict.cv.glmnet(..., s="lambda.min", type="link")` for a binomial model. Supply the fitted coefficients for that lambda and use **`--link identity` for the reported log-odds scale**. The alternative `--link logit` applies the inverse logit to every masked prediction and explains probabilities. Averaging probabilities over background rows retains their joint feature combinations. For the identity scale, the weighted expectation of each masked affine prediction can be evaluated from the weighted background feature means. Both options send the resulting coalition values to the same weighted regression. [Study sources](PAPERS.md)

```text
java -jar omicsmatic.jar kernelshap explain --model lambda-min.tsv --link identity --data held-out.tsv --background training.tsv --seed 191 --out explanation
java -jar omicsmatic.jar kernelshap summarize --values explanation/shap.tsv --out importance
```

The model TSV starts with `feature`, followed by one column per model output. It has one `(Intercept)` row and one row for each feature on the scale expected by the coefficients. Export encoded factor levels, interactions and scaling transformations as supplied to the fitted model. Both the explained and background TSVs start with a unique `sample` identifier followed by the named numeric feature columns. The explained table determines feature order. The command aligns background columns and coefficient rows by name. Optional `--weights` accepts `sample` and `weight` columns, one nonnegative finite weight for each background ID and a positive total. Explicit backgrounds make it possible to reproduce the author’s stratified sampling once the selected row IDs are available.

### Predictions from arbitrary models

An external model may provide already evaluated coalition predictions. Pass `--features features.txt` with one feature name per line and `--coalitions values.tsv` with columns `sample`, `mask` and one column per predicted output. In the mask `101`, the first and third coordinates come from the explained row. The remaining coordinate comes from each original background row in turn. Supply the weighted mean of these predictions. The full mask gives the prediction on the explained row. The empty mask must give the same baseline across all explained rows. Missing requested masks produce an error identifying the sample and coalition.

```text
java -jar omicsmatic.jar kernelshap explain --features features.txt --coalitions values.tsv --method exact --out result
```

### Enumeration, sampling and uncertainty

The regression fixes the intercept to the empty-coalition value and the sum of the feature coefficients to the full-minus-empty prediction. A coalition of size `k` receives weight proportional to `1 / [choose(p,k) k (p−k)]`. The following settings control the coalition design.

- `--method auto` uses full enumeration through eight features. Above that it uses hybrid estimation. Explicit `exact` requires all interior coalitions and grows exponentially. For a single feature the attribution is the prediction minus the baseline.
- `hybrid` enumerates sizes from 1 through `--hybrid-degree D` and their complements. The default degree is 2 for four through sixteen features and 1 for larger problems. Degree `floor(p/2)` covers all coalitions. `sampling` uses degree zero.
- In sampled iterations, coalition size is drawn with mass proportional to `1/[k(p−k)]` over the remaining sizes. Each sampled mask is paired with its complement. `--m` must be even and defaults to `2p` for hybrid and `8p` for pure sampling. The default convergence tolerance is 0.005 and the maximum is 100 iterations.
- The pooled normal equations determine the final estimate. For each feature and output the reported SE is `sqrt(V / n_iter)`, where `V` is the population variance of the individual iteration estimates. Stopping requires the largest SE for each output to be at most `tol` times that output’s attribution range. One iteration produces undefined SEs; the command returns the estimates and writes a warning. Nonconverged multi-iteration runs also retain their final estimates. A singular sampled design fails with a diagnostic and no result table.
- `--seed` uses the R Mersenne-Twister and rejection-sampling profile. Its Java default is 1 for repeatability. An R session without an explicit seed uses its current random stream. To replay recorded draws, use `--draws` in place of `--seed`. Supply `sample`, `iteration` (starting at 1), and `mask`. Each sample/iteration has `m` rows, with the second half the ordered complements of the first. Each mask must fall within the sampled sizes.

`shap.tsv` reports sample, output, feature, attribution and SE. Exact solutions write `NA` in the SE column because they did not estimate sampling uncertainty. `predictions.tsv` reports each prediction and baseline. `diagnostics.tsv` records iteration count and convergence per sample. Zero iterations identifies an exact result. The manifest fingerprints input files and records the number of features, outputs and explained samples.

The direct reference uses the genuine R package on 88 published aggregate oesophageal cancer strata, including both prediction scales and two model outputs. Separate controls exercise a nonlinear six-feature game with pairwise and higher-order interactions and an independent subset-marginal Shapley oracle. Across eight comparisons, the largest difference from R was 1.11 × 10⁻¹⁴ for 476 attributions and 3.42 × 10⁻¹⁵ for 288 finite SEs. Another 188 SEs were undefined in both outputs. [Numerical comparison](NATIVE-QUALIFICATION.json) [R reference](../../../tools/literature/kernelshap/native_reference.R) · [Packaged comparison](../../../tools/literature/kernelshap/qualify_native.py) · [R package reference](https://cran.r-project.org/package=kernelshap)
