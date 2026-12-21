# Leave-one-out model comparison

Use `loo compare` to compare models on paired observations. Use `loo r051` to fit or replay the four-component chromosome X mixture in [Fu et al., AJHG (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/). Replace `omicsmatic.jar` with your executable JAR. Choose a new output directory for each command.

**Check the diagnostics first.** A return code of 3 means a prerequisite is missing. Install it only where permitted or supply saved draws. A return code of 2 means the inputs, sampler or calculation failed. Read standard error, `analysis-status.json` and `WARNINGS.md` when present. Failed and skipped analyses publish no partial comparison. Even a successful run can carry convergence, sampling or importance-weight warnings.

## Compare your own models

```sh
java -jar omicsmatic.jar loo compare --files first.tsv,second.tsv --names A,B --chains 2 --out paired --no-config --no-log
```

Each tab-separated file starts with a unique observation `id`, an optional `r_eff` column, then one column per posterior draw with distinct headings. Use natural log likelihoods for the observed outcome, including normalization constants. Each row represents one unit to leave out. Exclude priors, the posterior density and warmup draws. Align observation IDs and outcome definitions across models. Commas separate filenames and names.

* For MCMC, concatenate equal-length chain blocks with at least six draws per chain. Set `--chains` to estimate relative efficiency from likelihoods using split chains. Alternatively supply positive per-observation `r_eff` and omit `--chains`. Omitting both assumes independent draws and issues a warning.
* `pointwise.tsv` gives the expected log predictive density (ELPD), effective number of parameters, LOO information criterion, Pareto shape k, effective sample size, Monte Carlo standard error, efficiency and smoothed tail length. The Java scorer normalizes in log space. The [PSIS documentation](https://mc-stan.org/loo/reference/psis.html) describes the tail fit. Inspect nonfinite k or k above the smaller of 0.7 and 1 − 1/log10(draws). Increase effective draws or refit influential observations directly before trusting an unstable comparison.
* `comparison.tsv` ranks models by total ELPD, highest first. Each difference is relative to the first model. Its standard error is the sample SD of the paired pointwise differences times the square root of the observation count. This assumes independent observational units. Account for clustering or residual linkage when defining the units. See [loo_compare](https://mc-stan.org/loo/reference/loo_compare.html). No exact refitting, moment matching or model stacking runs here.

## Fit the R051 mixture

Supply one row per distinct, LD-filtered variant with columns `id female_beta female_se male_beta male_se` separated by tabs. Harmonize alleles first. Multiply each sex’s effect and standard error by √(2f(1−f)), using that sex’s allele frequency f. The analysis expects these scaled inputs. Do not scale them twice.

```sh
java -jar omicsmatic.jar loo model --out model --no-config --no-log
```

Compile the emitted `model/r051.stan` with a working [CmdStan installation](https://mc-stan.org/docs/cmdstan-guide/). For example, on Linux with `CMDSTAN` set to the installation directory, run `make -C "$CMDSTAN" "$PWD/model/r051"`. On Windows build the corresponding `.exe` and keep its runtime libraries on PATH. Supply only a trusted executable built from the emitted source.

```sh
java -jar omicsmatic.jar loo r051 --input height.tsv --executable model/r051 --out fit --no-config --no-log
java -jar omicsmatic.jar loo r051 --input height.tsv --draws fit/draws.tsv --out replay --no-config --no-log
```

The second command needs only Java. Use exactly the data, model and priors that generated the draws. Draw files contain `prior chain draw pi0 pi1 pi2 pi3 sigma2`. Include all three priors. Start chains and draws at one within each prior, keeping each chain contiguous and all chains of a prior equally long. Use full precision. Each draw has positive weights summing to one and positive variance.

| Prior | Distribution of nonzero effect variance |
| --- | --- |
| 1 | Uniform(0, 1) |
| 2 | Inverse gamma(1, 1) |
| 3 | Inverse gamma(0.001, 0.001) |

The model puts Dirichlet(0.25, 0.25, 0.25, 0.25) on the component weights. Each component adds a rank-one covariance to the diagonal sampling variances. In female, male order the directions are (0, 0), (√2, 1), (1, 1) and (1, √2). LOO scores the joint two-sex observation for each variant under every draw. Following the [authors’ code](https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis), `classification.tsv` instead evaluates probabilities at posterior mean weights and variance. It labels the maximum only when its probability exceeds 0.8. This applies the authors’ classification rule to supplied variants. It does not select independent lead SNPs.

Defaults are four chains per prior, 2,000 warmup iterations and 2,000 saved draws per chain, seed 365, target acceptance 0.9 and tree depth 10. Set `--adapt-delta 0.99` to try a smaller integration step after divergences. The target must be strictly between zero and one. Expect longer runs. Keep the original warnings and compare estimates across fits before interpreting results. `--timeout` is in seconds per chain. Check `parameters.tsv` for undefined or elevated rank-normalized split and folded R-hat. Review fits above 1.01 before interpretation. Review rejected proposals, divergences, energy mixing and tree-depth warnings in the sampling run. Draw replay cannot recover sampler diagnostics from parameter values alone.

## Reproduce the public input and validation

Download the UKB height `*.height.bgen.stats.gz` files from Fu et al. ([female](https://doi.org/10.5281/zenodo.15125257), [male](https://doi.org/10.5281/zenodo.15148429), [sex-combined](https://doi.org/10.5281/zenodo.15131077), CC BY 4.0) and the [QC marker list](https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis/data/full_chr_qc_ld_table_noMHC.txt) into `source`. Keep the original filenames. Run these commands from the project root with Python 3.11 or newer. The preparation script checks the source hashes and marker order. Use the resulting `prepared/height.tsv` as the input for both commands above.

```sh
python -B tools/literature/loo/slices.py --source source --out prepared
```

For the independent comparison use R with [loo 2.10.1](https://mc-stan.org/loo/) and posterior 1.8.1. Set `R_LIBS` if necessary. This check recomputes bivariate likelihoods with the covariance determinant and inverse, calls R’s `relative_eff`, `loo` and `loo_compare`, then checks Java pointwise estimates, uncertainty, diagnostics, rankings and class probabilities on identical draws. See `audit/comparison.json`.

```sh
python -B tools/literature/loo/compare.py --jar omicsmatic.jar --input prepared/height.tsv --draws fit/draws.tsv --out audit
```

The separate [supplement audit](../../tools/literature/loo/study.py) requires pypdf 6.12.0. Save the [XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml), [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc1.pdf) and [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc2.xlsx) with their original filenames under `refs`. Its `prepare` function takes two Python Path objects, the reference directory and an existing empty output directory. It writes 510 estimates from Table S10 and returns the prior comparisons in Tables S11 and S12. All 30 shared height estimates agree after rounding. Table S12 prints −547.5 for the inverse gamma(1, 1) ELPD difference. Subtracting the displayed totals gives −547.6. Keep the printed difference.

## Scope of the rerun

Each public file yielded 4,393 chromosome X rows matching the authors’ marker list. Five failed the combined minor allele frequency cutoff (>0.01 required). Four duplicate IDs accounted for eight more excluded rows, leaving 4,380. This rerun uses fresh draws from CmdStan 2.40.0 on Windows. The authors reported Stan 2.21.0. The published tables do not contain the original posterior draws. A matching ranking does not establish equality of the chains or reproduce other traits.

## Check a small example

For a quick command-line check, use the two files in the format below. Repeat each row's four values three times to make 12 draw columns labelled d1 to d12. These toy observations only demonstrate the file format. The short chains should trigger diagnostic warnings.

| File | id | First four log likelihoods |
| --- | --- | --- |
| first.tsv | x | −1, −2, −1.5, −0.7 |
| first.tsv | y | −0.4, −0.6, −0.7, −0.1 |
| second.tsv | x | −0.8, −0.9, −0.6, −0.7 |
| second.tsv | y | −0.2, −0.5, −0.4, −0.7 |

To run with explicit efficiencies, put `r_eff` immediately after `id` and before d1 in both files. For example, set each value to 0.5 and save as `a.tsv` and `b.tsv`.

```sh
java -jar omicsmatic.jar loo compare --files a.tsv,b.tsv --names A,B --out specified --no-config --no-log
```
