# sccomp differential composition and variability

The `sccomp` command operates on cell-group counts per biological sample. The upstream adapter fits the sum-constrained beta-binomial model with Bioconductor sccomp 2.0.0. Native Java commands prepare counts, test fitted effects, predict proportions and evaluate pointwise likelihoods. The sccomp package provides the posterior samples used by the native tests. [Original model](https://doi.org/10.1073/pnas.2203828120) · [Pinned source](https://github.com/MangiolaLaboratory/sccomp/tree/a4668822705280dfc67d029e9b1faadfe504ca00)

### Counts and fitting

```sh
omicsmatic sccomp prepare --cells nuclei.tsv.gz --sample-column library \
  --group-column cell_type --cell-column barcode --covariates condition,donor --out prepared

omicsmatic sccomp original --counts prepared/counts.tsv \
  --composition '~condition + donor' --variability '~condition' \
  --method hmc --cores 2 --seed 719 --out fitted

omicsmatic sccomp posterior-test --draws fitted/posterior-draws.tsv.gz --out tested
```

Use `--cells` for one row per observed nucleus or cell, or use `--counts` for one integer count per sample and group. Use one sample ID per independently sampled library. A pooled library retains its own sample ID. For paired samples include an appropriate donor term in the design. The example assumes each donor has multiple conditions. Supply an identifiable design for an unpaired study.

`counts.tsv` retains each sample's covariates. `samples.tsv` gives the exposure, the total count across groups. Missing combinations of observed sample and group labels receive zero with a warning. Confirm that the assay measured each such combination. A group absent from the complete source has to be declared explicitly in an aggregate input if it belongs in the analysis. Repeated barcodes across samples are allowed. `--cell-column` detects repeated identifiers within a sample.

Use `--proportions FILE` when the observed inputs are actual sample proportions and retain their biological grouping. The original performs continuous beta regression for these inputs.

Use `--remove-outliers true` for the original package's outlier detection and refitting. `--method pathfinder` selects the package default. `hmc` and `variational` are also available. The original run writes the model, diagnostic information and sample-level results locally. [Runtime instructions](ORIGINAL.md)

### Posterior testing

Each input row represents a fitted coefficient draw. The long header is `cell_group, parameter, component, chain, draw, value` in tab-separated format. Chain is optional if draw IDs are globally unique within each effect. The source accessor can leave the chain column empty. The native test preserves those global IDs, warns about the missing chain metadata, and rejects duplicate IDs or a mixture of labeled and unlabeled rows. Composition values are the source beta coefficients. Variability values are the **negative** of the fitted normalized concentration coefficient, as returned by sccomp's variability contrast accessor. The alternative `cell_group,parameter,chain,draw,beta` input represents composition draws.

For each coefficient, the native test reports the median and the type-7 equal-tailed interval from sccomp 2.0.0. With threshold `t`, the reported posterior null probability is one minus the larger of the two proportions of draws strictly above `t` and strictly below `−t`. Draws at a boundary count in neither tail. The source ranks the probabilities within each parameter and component, then computes their cumulative mean for the Bayesian FDR. Character cell groups use C-locale ordering to resolve ties. `--threshold` defaults to 0.1 on the fitted coefficient scale. The default `--false-positive-rate 0.05` produces a 95% interval.

A linear contrast table has the columns `component,contrast,parameter,weight`. Define all component terms for each contrast. For example, in a no-intercept design a stimulated-minus-control contrast has weights +1 and −1 for the two condition coefficients. Draws are joined by chain and draw before subtraction. The two output files are `contrast-draws.tsv` and `tests.tsv`.

```sh
omicsmatic sccomp posterior-test --draws fitted/posterior-draws.tsv.gz \
  --contrasts weights.tsv --threshold 0.1 --out contrasts
```

### Predictions and pointwise likelihoods

`sccomp predict --coefficients COEFFICIENTS --design DESIGN --out NEW` requires the same coefficient scale, factor levels, intercept and column coding as the fitted model. Supply `--observed COUNTS` for sample-level residuals or `--draw-output true` for per-draw proportions. [Prediction checks](REVIEW.md)

`sccomp likelihood --input OBSERVATIONS --mode counts --out NEW` consumes `sample,cell_group,draw,mu,precision,count,exposure`. Supply the fitted model's mean proportion and positive concentration. Its two beta shapes are `mu × precision` and `(1 − mu) × precision`. For the proportion model, use `--mode proportions` and the column `proportion`. Optional columns are `chain` and `included`. Excluded observations are omitted from the likelihood as in the source's retained-index calculation. Each row of `log-likelihood.tsv` is one observation in one draw.

**If a run skips or fails**, read standard error and `WARNINGS.md` in the output directory. Exit 3 gives the missing input, runtime or prerequisite. Restore it and retry in a new directory. Exit 2 identifies invalid data, a design problem, or an execution failure. Inspect the original fitting diagnostics before interpreting posterior effects. [Paper evidence and study-specific limitations](PAPERS.md)

### Reopening a fitted model

The original adapter keeps its model object, CmdStan draws and a restore script together under `original/`. Keep this directory private when fitting individual-level data. To reproduce the native method comparison, restore its verified private archive and run from the extracted `evidence` directory. If its original location has changed, reattach the retained CSV chains in R.

```r
fit <- readRDS("fit.rds")
chain_files <- sort(list.files("cmdstan", pattern = "[.]csv$", full.names = TRUE))
attr(fit, "fit") <- cmdstanr::as_cmdstan_fit(chain_files)
results <- sccomp::sccomp_test(fit)
```

`native_fit.R` records the benchmark design and original sampler settings. `native_reference.R` generates reference summaries and pointwise likelihoods. `native_compare.py` runs the packaged Java commands against them. Two draw profiles exercise both the original accessor's empty chain column and explicit chain labels recovered from CmdStan. [Comparison scripts](../../../tools/literature/sccomp) · [Tested executable and source revision](BUILD.json)
