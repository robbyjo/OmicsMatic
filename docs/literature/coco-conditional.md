# CoCo conditional tissue–gene associations

`coco-conditional stepwise` runs forward conditional analysis in Java for precomputed human association summaries. It follows the [R015 regional script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP13.coTWAS_Analysis/conditional_analysis/5.stepwise.conditional.R), [postprocessing](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP13.coTWAS_Analysis/conditional_analysis/6.postprocess.R) and [CoCo 0.1.0](https://github.com/theboocock/coco/tree/35bf5e76001312bc4e0ac45d263e6c7bff41e473/R).

**Interpretation warning.** The [paper](https://doi.org/10.1038/s41588-026-02646-3) describes forward joint regression and r < 0.9. The released script calls the conditional branch with `joint=FALSE`, a P threshold of 1 and a step limit equal to the retained regional row count. CoCo excludes candidates if absolute correlation with any selected predictor exceeds 0.9. Equality is allowed. The command matches the executable settings. A selected row need not be significant.

## Run

```sh
java -jar omicsmatic.jar coco-conditional stepwise --input stats.tsv --matrices matrices.tsv --out new-results
```

Prepare region assignments, meta-analysis rows, predictor variances and weighted correlations upstream. The study's [summary preparation](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP13.coTWAS_Analysis/conditional_analysis/3.input.preprocess.R) pools predicted-expression variances with square-root effective sample size weights. The [matrix script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP13.coTWAS_Analysis/conditional_analysis/4.corr.matrix.R) uses cohort-weighted predicted-expression correlations. A variant LD matrix is unsuitable here.

Example tab-separated `stats.tsv` uses a globally unique tissue–gene ID, positive predictor variance GVAR, N greater than 1, signed meta-analysis beta, positive standard error and a two-sided P value. Supply all intended rows. There is no additional marginal P or FDR filter.

```text
Region	ID	GVAR	N	beta	SE	p
north	gene1.CN	0.5	502	0.31	0.051	1.2e-9
north	gene1.HP	0.7	490	0.19	0.073	0.0092
south	gene2.CN	0.8	509	0.05	0.062	0.42
```

Example `matrices.tsv` gives one file per multi-row region. Resolve relative file paths from this index. Omit the index if all regions are singletons.

```text
Region	file
north	north.tsv
```

Example `north.tsv` gives a symmetric matrix with matched ID sets on both axes and a positive diagonal. Preserve the source weights. Predictor order may differ from summary order.

```text
ID	gene1.CN	gene1.HP
gene1.CN	1	0.48
gene1.HP	0.48	1
```

## Read the output

* `regions.tsv` records alignment counts, phenotype variance estimates and matrix hashes. For each multi-row region, Java excludes all-NA columns, intersects IDs in matrix row order and keeps the first occurrence of each exact beta before stable sorting by marginal P. Inspect excluded summaries in `omitted.tsv`.
* `results.tsv` reports effects in step order within each region. The initial row uses the largest absolute marginal Z and a two-sided normal P. At each later step, CoCo selects the largest absolute conditional Z and resolves ties by current order. Singletons retain their supplied P. A later candidate with P equal to 1 stops selection and is excluded. Inspect remaining IDs in `unselected.tsv`.
* Estimated phenotype variance is the median of GVAR × N × (SE² + beta² / (N − 1)). CoCo derives effective N from this variance and the summary statistics. Java incrementally factors the selected covariance block using the smaller effective N for each off-diagonal pair. It computes the [conditional effect and standard error](https://github.com/theboocock/coco/blob/35bf5e76001312bc4e0ac45d263e6c7bff41e473/R/conditional_algebra.R) at entry. Earlier estimates remain at their entry values.
* `Adjusted_Beta` scales each conditional beta by the square root of its GVAR. `Adjusted_OR` exponentiates that value. Interpret it as an odds ratio only with log-odds input. `p_new.adjusted` applies Benjamini–Hochberg to all returned rows, including singletons. `fdr_01` tests that value against 0.01 inclusive. **Include every study region in one run for genome-wide correction.** A subset run only adjusts over that subset.

**SKIP3** means restore missing files or add the required matrix index entries. **FAIL2** means check identifiers, partially missing correlations, summary ranges and estimability. The original stepwise routine errors on tied initial absolute Z scores or a step with no candidates after filtering. Java reports these cases explicitly and rejects singular conditioning blocks without applying a ridge correction. Read `WARNINGS.md` and `analysis-status.json`, then retry in a new directory.

## Reproduce the comparison

Use Python 3.11+, R with tibble and the packaged Java command. The CLI itself needs no R runtime. Run from this directory with absolute executable paths.

```sh
python coco-conditional/verify.py --java JAVA --jar JAR --rscript RSCRIPT --work NEW_DIR --receipt NEW.json
```

The verifier downloads five public R scripts from the commits linked above and checks their SHA-256 hashes before execution. For an offline comparison provide `--source DIR` with `prep_dataset_coco.R`, `conditional_algebra.R`, `get_betas.R`, `stepwise_run.R` and `5.stepwise.conditional.R` as original bytes. The [reference runner](coco-conditional/reference.R) evaluates the released selection block with tibble inputs, preserving the authors' column unwrapping.

The check compares selection order, regional effects, odds ratios, P values and pooled adjustment for 35 returned rows across four synthetic regions. It also exercises duplicate effects, missing IDs, all-NA columns, boundary correlations, an exact P of 1, collinearity and a singular block. The original participant-level inputs and paired regional summaries and matrices were unavailable. This test establishes software behavior on the stated inputs only.
