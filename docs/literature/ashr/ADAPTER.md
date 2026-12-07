# Original ashr and P244 enrichment inputs

OmicsMatic runs the original ashr 2.2-63 R package to estimate an empirical-Bayes prior for a family of effects and calculate posterior estimates, sign probabilities and false-sign rates. P244 fitted one model across platelet disease-gene enrichments and a separate model across PanglaoDB cell-marker enrichments. The authors supplied Fisher log odds ratios and standard errors, then displayed the posterior probability of positive enrichment and the local false-sign rate by factor and phase in Figure S20. [P244](https://doi.org/10.1016/j.ajhg.2025.07.003) · [Figure code](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/figure_scripts/Fig4EF_S18-S20_platelet_factor_enrichments.Rmd) · [Native fitting and posterior methods](NATIVE.md)

## Run the platelet analysis

Create a tab-delimited count file for each family with the following header. Each row represents one factor–gene-set combination. Retain the factor and phase in a stable unique ID or an accompanying annotation table.

```text
id	top_in	top_out	background_in	background_out
```

The first two counts divide the factor's prioritized genes into members and nonmembers of the target gene set. The last two divide the full background of unique mapped genes the same way. In P244 the full background includes the prioritized genes. The preprocessing command begins with these counted tables. The original workflow chooses prioritized variants and performs variant-to-gene mapping upstream. [Enrichment evaluation script](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/src/evaluate_gleanr_permutations.R) · [Exact Fisher helper](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/src/factorEvaluationHelper.R#L557-L576)

```sh
java -jar omicsmatic.jar ashr fisher --input platelet-counts.tsv --out platelet-effects
java -jar omicsmatic.jar ashr original --input platelet-effects/effects.tsv --out platelet-fit
java -jar omicsmatic.jar ashr fisher --input panglao-counts.tsv --out panglao-effects
java -jar omicsmatic.jar ashr original --input panglao-effects/effects.tsv --out panglao-fit
```

`effects.tsv` contains `id`, `betahat` and `sebetahat`. Java calculates the natural log of the conditional maximum-likelihood odds ratio from Fisher's exact test. It computes the standard error as the square root of the sum of the reciprocals of the four cell counts. Any zero cell gives an `NA` standard error. Odds-ratio estimates at the boundary can yield infinite log odds. These rows retain their IDs. The companion `fisher.tsv` preserves the counts, two-sided P value, odds ratio and central exact confidence interval. The authors passed 0.9 to R's logical `conf.int` argument, which enables the default 95% confidence interval. The original figure used unmodified counts. The separate `--pseudocount 1` option reproduces the authors' auxiliary analysis by adding one to all four cells.

The independent direct-R comparison covered all 60 tables across the 12 platelet rows, nine original PanglaoDB rows and nine separately labelled augmented Enrichr rows, each evaluated with zero and one pseudocount. Across 360 P values, conditional odds, interval bounds, log effects and standard errors, the maximum finite absolute difference was 1.42 × 10⁻¹⁴. The two zero-cell platelet rows retained the negative-infinite effects and missing errors returned by the study helper. [Packaged comparison](ADAPTER-DIAGNOSTICS.json) · [Study figures and marker sources](PAPERS.md)

## Select the R runtime

Install R and the CRAN ashr 2.2-63 package with its dependencies. An existing compatible user library can be selected with `--r-library DIR` or `R_LIBS_USER`. When neither is configured, the CLI also checks its user-local ashr and CAUSE libraries. Supply `--rscript FILE` to select Rscript explicitly. Missing R, an unavailable package or a version mismatch yields **SKIP3** with installation or restoration instructions. [CRAN ashr](https://cran.r-project.org/package=ashr) · [Original source archive](https://cran.r-project.org/src/contrib/ashr_2.2-63.tar.gz)

```sh
Rscript --vanilla -e 'install.packages("ashr", repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'stopifnot(packageVersion("ashr") == package_version("2.2-63"))'
```

## Model options

The original operation reads a tab-delimited file, optionally gzip-compressed, with a distinct `id` string per row and numeric `betahat` and `sebetahat`. The same underlying true effect is the scalar parameter of each row. Input estimates are pooled across rows to fit the prior. Retain multiple experimental conditions as separate families when the study analyzes them separately.

With no model flags the adapter calls `ashr::ash(betahat,sebetahat)` with the input vectors. The defaults use a zero-centered mixture of uniforms including a point mass, Gaussian likelihood, null-biased prior on mixture weights and the mixSQP optimizer.

| Option | Original behavior |
| --- | --- |
| `--mixcompdist` | Use `uniform`, `halfuniform`, `normal`, `+uniform`, `-uniform` or `halfnormal`. |
| `--mixsd`, `--gridmult`, `--mode` | Set a comma-separated list of positive ashr component scales, the automatic grid ratio above one, or a finite common mode. The source uses supplied scales as half-widths for the uniform family. |
| `--method` | `fdr` and `shrink` are the original presets. Alternatively set `--pointmass true\|false` and `--prior nullbiased\|uniform\|unit` directly. |
| `--nullweight`, `--optmethod` | Supply a positive null-component prior weight or select `mixSQP`, `mixEM`, `cxxMixSquarem`, `mixVBEM` or `w_mixEM`. The `unit` prior requires `mixVBEM`. |
| `--df` | Select a scalar positive Student-t degrees of freedom. The source interprets `Inf` as the Gaussian likelihood. It rejects a normal mixture with finite degrees of freedom. |
| `--prior-file`, `--fix-g` | Supply `component,weight,a,b` for uniform components, `component,weight,mean,sd` for normals, or all six fields for truncated normals, as a TSV. The adapter fixes the supplied weights by default. Use `--fix-g false` to estimate weights on that component grid. |
| `--posterior-weights true` | Write the original component posterior probabilities, one row per input ID and one column per fitted component. |
| `--ci-level`, `--ci-lfsr` | Request original equal-tailed posterior intervals with `ashci`, optionally restricted to observations at or below an LFSR threshold. The source uses a numerical inversion tolerance of 0.001. |
| `--timeout-seconds` | Maximum running time for the R child process. The default is 86,400 seconds. |

```sh
java -jar omicsmatic.jar ashr original --input effects.tsv --mixcompdist normal \
  --posterior-weights true --ci-level 0.95 --out learned
java -jar omicsmatic.jar ashr original --input new-effects.tsv --prior-file learned/prior.tsv \
  --posterior-weights true --ci-level 0.95 --out posterior
```

## Results and warnings

`results.tsv` preserves row order and IDs and contains the original `NegativeProb`, `PositiveProb`, `lfsr`, `svalue`, `lfdr`, `qvalue`, `PosteriorMean` and `PosteriorSD` fields. Student-t runs also report `df`. `prior.tsv` records every fitted component including zero weights. `fit-summary.tsv` includes log likelihood, log likelihood ratio, observation count, weight-fit exclusions and component count. The complete R result is saved to `original/fit.rds`. Requested optional files are `credible-intervals.tsv` and `posterior-weights.tsv`.

**Check `WARNINGS.md` and stderr before using the results.** Original ashr excludes missing estimates or errors and observations with zero or infinite SE when learning mixture weights. Its returned observation-level values remain available. A missing estimate can receive values determined by the fitted prior. With multiple excluded rows, the original component-probability matrix can return nonunit row sums. The two platelet rows have sums 1.74273 and 0.257269 with `--posterior-weights true`. These rows are marked in the warnings and retain the values returned by R. For the two platelet rows with infinite effects and missing SE, ashr returns posterior probabilities and an NA fit log likelihood and log likelihood ratio. Inspect affected rows before interpreting them as evidence. The wrapper exposes upstream optimization and numerical warnings together with any returned nonfinite posterior statistics. Select a supported combination or inspect the original R log on **FAIL2**. After a failure, partial R objects are retained under `diagnostic-original`; completed scientific tables are published only after validation. Every run needs a fresh output directory. `analysis-status.json` and `manifest.yaml` record the outcome, options and checksums.
