# MRLocus cis-Mendelian randomization

Use `mrlocus` for one exposure, one outcome and one autosomal target gene at a time. Java aligns summary statistics and selects instruments. The fit calls the R package's `extractForSlope` and `fitSlope` for a Bayesian slope (`alpha`) and dispersion (`sigma`) across independent instruments. Review the [study mapping and verification](literature/mrlocus/README.md) before interpreting results.

## Run a synthetic check

Use the path to your packaged JAR as `omicsmatic.jar`. The commands below assume Rscript on PATH for the example generator and checker. Supply the full executable path to the analysis.

```sh
Rscript --vanilla docs/literature/mrlocus/verify.R generate synthetic
java -jar omicsmatic.jar mrlocus --mode prune --input synthetic/summary.tsv --ld synthetic/ld.tsv --chr 1 --start 300000 --end 301000 --out selection
java -jar omicsmatic.jar mrlocus --input synthetic/summary.tsv --ld synthetic/ld.tsv --chr 1 --start 300000 --end 301000 --rscript /path/to/Rscript --out fitted
Rscript --vanilla docs/literature/mrlocus/verify.R verify fitted 10000
```

Pruning needs only Java and the two input tables. The fit requires `mrlocus` 0.0.26 and compatible `rstan` with `Rhat`, `ess_bulk` and `ess_tail`. Where permitted, use a private R library. Set `R_LIBS_USER` in the calling environment to its existing absolute directory so Rscript sees it under `--vanilla`. An example installation from [R-universe](https://mrcieu.r-universe.dev/mrlocus) follows. Source builds may also require an R-compatible C++ toolchain.

```r
install.packages("mrlocus", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
stopifnot(as.character(packageVersion("mrlocus")) == "0.0.26", requireNamespace("rstan"))
```

**If installation is disallowed, skip the fit.** This CLI never installs or downloads software. Run `--mode prune` separately to inspect the selected instruments.

## Required inputs

Both files are tab-delimited with unique headers. Plain text and `.gz` are supported.

* `--chr` is 1 through 22. `--start` and `--end` are the first and last bases of the gene body, one-based inclusive. Use one genome build and forward strand for all data.
* `--input` contains one row per biallelic SNP, already matched by position across the exposure and outcome. Required column names follow.

```text
variant	chr	bp	maf	p_exposure	effect_exposure	other_exposure	beta_exposure	se_exposure	effect_outcome	other_outcome	beta_outcome	se_outcome
```

Use unique identifiers beginning with a letter or digit and containing only letters, digits, dots, underscores, colons and hyphens. Positions must be unique within each chromosome. Enter minor allele frequencies in [0, 0.5], exposure P values in [0, 1], signed effect estimates and positive standard errors. Use additive effects or log odds on consistent scales. Confirm the effect alleles independently, especially for A/T and C/G. Only uppercase A, C, G and T are supported. The outcome pair must match the exposure pair exactly or in reverse order. The program negates the outcome effect for a reversed pair. For a negative exposure, it then flips both effects and the common allele labels. No strand inference, liftover, imputation or sample overlap correction is performed.

* `--ld` is a square matrix of **signed genotype correlations r** from an ancestry-matched sample. Supply exactly the SNPs on the target chromosome within the gene body plus 200,000 bases on either side, with MAF > 0.01 and exposure P < 5 × 10⁻⁸. The first column is named `variant` and contains the row IDs. All remaining column names are the same IDs in any order. Require exact symmetry, unit diagonal, entries in [−1, 1] and minimum eigenvalue ≥ −10⁻⁸. A matrix of squared correlations can pass these checks and cause under-pruning. Verify the scale upstream. The dense matrix limit is 1,000 eligible SNPs.

Selection proceeds by increasing exposure P with ties in input order. Each retained SNP excludes all later candidates with |r| ≥ 0.1. Check that censored P values or rounding have not changed the ranking. No outcome significance filter is applied.

## Results and failure handling

Use a new `--out` directory for each run. Both modes produce `selection.tsv` in input order with per-SNP decisions, first blocking lead and sign changes. `instruments.tsv` records aligned, positive-exposure leads in selection order. The manifest includes input and output hashes. A fit needs at least two independent instruments. The package's single-cluster simulation is excluded.

The R fit runs four serial chains with half of each chain as warmup. Defaults are `--iterations 10000` per chain, `--seed 4321` and `--timeout 3600` seconds. Choose an even count from 1,000 through 100,000. The product of instrument count and iterations is limited to 4,000,000 for memory use. The sampling controls are `adapt_delta = 0.99` and `max_treedepth = 12`.

* `results.tsv` gives posterior means, standard deviations, medians and equal-tailed 95% credible intervals. Alpha is on the outcome scale per unit exposure. Sigma describes between-instrument dispersion on the outcome scale. Interpret a slope only after checking the assumptions of Mendelian randomization and residual LD.
* `priors.tsv` records upstream data-dependent priors. `versions.tsv` gives R and package versions.
* `parameters.tsv` contains rank-normalized R-hat and bulk and tail effective sample sizes. Indexed betas use the order of `instruments.tsv`. `chains.tsv` records draws, divergences, maximum tree depth and energy diagnostics.

**Check stderr, `WARNINGS.md` and `analysis-status.json`.** A completed fit emits an interpretation warning and exits 0. **SKIP3** means a missing input or unavailable runtime. Restore files, check `--rscript` and `R_LIBS_USER`, and install only if permitted. **FAIL2** means incorrect data, arguments or a failed fit. Inspect the warning, run pruning alone, check effect scales and data-dependent priors, and revisit sampling if needed. No partial estimates are published on either exit. After a failed fit, retry in a different directory.

The fit rejects sampling warnings, incomplete or nonfinite draws, divergences, saturated tree depth, E-BFMI below 0.3, R-hat ≥ 1.01 or either ESS below 400 for any parameter including log density. Increasing iterations can help low ESS. Divergences need model and input review. These are local quality requirements and do not establish validity of the instruments.
