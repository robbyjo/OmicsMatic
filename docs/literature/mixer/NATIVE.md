# Native Java MiXeR analyses

These commands calculate genetic architecture from fitted MiXeR models, combine pruning replicates and check published study tables. Run them as `java -jar omicsmatic-0.4.1.jar mixer <operation>`. The corresponding fit and test commands use the upstream likelihood engine. [Original adapter](ADAPTER.md) · [Pinned MiXeR engine](https://github.com/precimed/mixer/tree/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b)

## Architecture from a fitted model

```sh
java -jar omicsmatic-0.4.1.jar mixer architecture --input fit/original/model.json --out architecture
```

`architecture.tsv` contains one estimate per named parameter. For a univariate model, the causal variant count is the fitted causal proportion times the number of reference SNPs. The SNP heritability is the non-null effect variance times that proportion times the total reference heterozygosity. The original model uses the empirical factor 0.319 to estimate how many causal variants explain 90% of SNP heritability, denoted `nc@p9`. A chromosome-specific fit uses the reference SNPs on that chromosome. [Original uncertainty and parameter functions](https://github.com/precimed/mixer/blob/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/precimed/mixer/utils.py)

The three bivariate mixture proportions correspond to trait-1-only, trait-2-only and shared effects. Each trait’s marginal proportion includes its shared component. The command returns the unique, marginal and shared counts, both heritabilities, genetic correlation, Dice coefficient, the fitted shared-effect concordance and the original relative-component measures. The correlation `rho_beta` describes effects in the shared component, whereas `rg` describes genome-wide genetic correlation. `rho_zero` is the fitted residual correlation.

## Combining LD-pruning replicates

```sh
java -jar omicsmatic-0.4.1.jar mixer combine --inputs replicate-files.txt --out combined
```

List one original JSON file per line in the replicate manifest. Relative paths are resolved from that manifest’s directory. Put the same trait or ordered pair, and the same fitting stage, in a group. The release’s example uses 20 pruned fits and their corresponding tests. A missing replicate generates a warning identifying the missing path and the retained analysis uses the available replicates. Review these warnings before interpreting a replication interval.

`combined.json` uses the original `mixer_figures.py combine` field names. The table of `ci` entries gives the mean, median, population standard deviation, minimum and maximum across replicate point estimates. The shared-effect concordance is calculated separately for every replicate before aggregation. The command also aggregates available QQ, power and PDF arrays, retains the replicate power curves and converts each bivariate brute-force likelihood grid to shared-variant counts. For univariate fits, model-selection values give the infinitesimal model’s information criterion minus the mixture model’s. For bivariate fits with an overlap grid, each contrast compares the fitted model to either the minimum or maximum overlap. Missing model comparisons appear as JSON null. [Original replicate aggregation](https://github.com/precimed/mixer/blob/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/precimed/mixer/figures.py)

## Sample size for discovery saturation

`mixer power --input model.json --threshold 0.9 --out power` reads a univariate MiXeR test result or combined replicate result. For each supplied discovery-yield curve, it interpolates the fraction of SNP heritability explained by genome-wide significant variants at the current sample size. It also inverts the curve to estimate the sample size needed for the specified target fraction. Both operations interpolate linearly in log10(sample size), as in the original plotting function. The default target is 90%. [Original power plot calculation](https://github.com/precimed/mixer/blob/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/precimed/mixer/figures.py)

Read the central estimate in `power.tsv`. A combined input produces the projection from its mean curve, plus a population standard deviation calculated from the separate replicate projections. `power-replicates.tsv` records those individual values. A missing curve is skipped. If the target or current sample size lies outside the supplied curve, the command reports a failure and names the quantity. Supply a curve spanning the requested value. These sample-size estimates depend on the fit, reference and hypothesis threshold used to generate the curve.

## Published summary tables

```sh
java -jar omicsmatic-0.4.1.jar mixer eligibility --input univariate.tsv --threshold 12000 --out eligible
java -jar omicsmatic-0.4.1.jar mixer overlap --input components.tsv --out overlap
```

For `eligibility`, supply tab-separated columns `trait`, `n_eff`, `h2`, optional `reported_product`, and `override_reason`. Use the study’s heritability scale. The threshold is strict. If a reported power product is supplied, the decision uses it and the output still retains the product computed from the supplied marginals. A nonempty exception reason admits a trait explicitly. Use an empty final field for an ordinary decision. This reproduces the distinction between the reported AN product (11,800) and its inclusion by exception in the psychiatric study. [Study Methods and inclusion rule](https://www.nature.com/articles/s41586-025-09820-3)

For `overlap`, supply tab-separated columns `trait1`, `trait2`, `unique1`, `unique2`, `shared` and `rho_beta`. The three component sizes must use the same scale, for example the estimated numbers of variants explaining 90% of heritability. If the two marginal counts are A and B and the shared count is S, Dice is 2S/(A+B) and genome-wide genetic correlation is ρS/√(AB). The fraction of concordant shared effects is ½ + asin(ρ)/π under the fitted bivariate Gaussian. Input from a printed table can differ from full-precision replicate results, both through rounding and through averaging nonlinear statistics.

**Diagnostics.** Review `WARNINGS.md` when only a subset of replicates contributed, when a zero component left a ratio undefined or when an eligibility exception affected selection. Restore the named files after exit 3. After exit 2, correct the identified format, parameter or output-directory error and rerun in a new directory. Every finished bundle records the analysis status and input hashes.
