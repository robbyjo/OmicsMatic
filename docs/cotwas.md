# coTWAS association tests

This native Java command implements the site and cross-site association stage of [Rossi et al., Nature Genetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/). It uses precomputed expression predictions. See [the author scripts for STEP13](https://github.com/fabiana1rossi/coTWAS/tree/088fed14499626694aec303f6924164674c54a3a/STEP13.coTWAS_Analysis).

```sh
java -jar omicsmatic.jar cotwas --input predictions.tsv.gz --samples sites.tsv \
  --models coefficients.tsv --out new-directory --no-config --no-log
```

## Prepare the inputs

Use tab-separated UTF-8 files with headers. Gzip files must end in `.gz`. Pick independent cohorts and an identical outcome definition across sites. For the paper's analysis, restrict to externally validated genes with positive adjusted R² and Pearson correlation, average network predictions within modalities, and select the model in advance. Keep genotype imputation, prediction training and validation separate from the association sample.

* `--samples` starts with `site id Dx Sex`. Use a unique joined family and individual key per site for `id`. Use `1` for controls and `2` for cases, with two sex levels per site. Append the site's selected genomic eigenvariates as numeric `C1 C2 ...` columns. Mark a covariate unused at a site with dots for the entire site.
* `--input` has `tissue gene site id C E M I`. Group rows by tissue and gene, then site. Include one prediction row per sample at a contributing site, in any sample order. Omit a whole unavailable site for that gene. A dot indicates an absent modality across the whole block. Use CIS (`C`), EpiXcan (`E`), MODULE (`M`) and INGENE (`I`) in the training units.
* `--models` has `tissue gene model intercept C E M I`. Supply one independently fitted additive linear model per used multimodal combination. A dot marks every excluded coefficient. Give numeric zeros explicitly for included zero slopes. Allowed combinations are `CI CM EI EM MI CMI EMI`. If a site has only a subset of the selected modalities, provide the trained model for precisely that subset. Single modalities use the prediction itself and need no coefficient file.

For example, these rows apply the three-component fit when available and its independently trained two-component fit at sites lacking MODULE.

```tsv
tissue	gene	model	intercept	C	E	M	I
dlpfc	G1	CMI	0.2	0.7	.	-0.45	0.35
dlpfc	G1	CI	0.1	0.6	.	.	0.4
```

## Interpret the output

`sites.tsv` gives the fitted modality combination and sample count. The logistic model regresses case status on prediction, sex and eigenvariates. `beta` is log odds per unit of predicted expression. `wald_p` tests that coefficient. `lrt_p` compares against the covariate-only fit. `pseudo_r2` follows the six-significant-digit Nagelkerke output. The reverse linear model regresses prediction on diagnosis and the same covariates.

`meta.tsv` reports both association summaries from the authors' `perform_meta_analysis` function. `stouffer_p` combines **unsigned logistic likelihood-ratio p-values** with square-root sample-size weights. Opposite effects can yield a small combined p-value. Inspect the signed logistic REML estimate, `wald_p` and the fixed-effect Cochran `q_p` before interpreting it. The linear model pools Fisher-transformed partial correlations. Both fits follow the study's half-step REML scoring with a 10,000-iteration cap. The authors compute Stouffer inside the function but omit it in the final assembled data frame. This command exposes it directly.

`screen` requires at least 32 contributing sites, logistic Q p-value above 0.001 and a computable Stouffer result. `--min-sites N` can change the count for exploratory analyses, with N at least two. Only probabilities strictly between zero and one contribute to Stouffer. Check `stouffer_sites` for omissions. One-site results retain the site fit with pooled results marked `NA`. All rows remain visible. Passing the screen says nothing about significance after multiple testing. Conditional CoCo analysis, postselection, leave-site-out checks and biological replication are outside this command.

**Warnings and errors.** Check standard error, `analysis-status.json` and `WARNINGS.md`. Exit 0 with warnings preserves screened rows for review. **SKIP3** means a prerequisite is absent. Restore the file or supply the independent coefficients. **FAIL2** means inputs or fits failed. Check group order, complete sample sets, dosage units, constant columns, collinearity and separation. Correct the cause and use a fresh output path. Both nonzero statuses suppress result tables.

## Reproduce the comparison

[The comparison record](literature/cotwas/R015-RESULTS.json) lists exact package versions, input hashes, diagnostics and errors. The [verifier](literature/cotwas/verify.py) downloads the two pinned scripts, checks SHA-256 and evaluates their unmodified `analyze_gene` and `perform_meta_analysis` function bodies using [synthetic data](literature/cotwas/reference.R). It requires R with the listed packages, including [metafor 4.8-0](https://cran.r-project.org/src/contrib/Archive/metafor/metafor_4.8-0.tar.gz) and [metap 1.12](https://cran.r-project.org/src/contrib/Archive/metap/metap_1.12.tar.gz). Production uses Java alone.

```sh
python3 docs/literature/cotwas/verify.py --jar omicsmatic.jar --work new-verification --receipt report.json
```

The checker tests all 11 modality patterns, incomplete combinations, varying covariates, shuffled IDs, sign reversal, one-site results and the 32-site boundary. It compares 183 site fits and 11 gene summaries. Rows, IDs, counts, modalities and screening decisions must match exactly. Numeric tolerance is 10⁻⁸ relative or 10⁻¹⁰ absolute, with only the relative tolerance applied to magnitudes at most 10⁻⁸. The Java output also exposes Q and tau², which the authors' function does not return separately. No patient data are used.
