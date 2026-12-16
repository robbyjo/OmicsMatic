# GenoPred reference scores and MCS sample QC

[Study R039](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) used GenoPred to identify the MCS comparison sample. The [MCS cohort guide](https://cls-genetics.github.io/docs/MCS.html) describes five reference groups, an elastic net and a PC1 exclusion rule. The investigators' fitted model, training seed and participant data were unavailable. The checks here use synthetic, anonymous components and labels.

## Inputs and fitting

Start with tab-separated PC score **sums in a shared reference basis**. Use the same variants, strand, allele order and loadings for both matrices. The upstream [PLINK step](https://github.com/opain/GenoPred/blob/278467b944dc9a119d574c8b730cb76e8775627f/functions/plink.R) scores both panels after harmonization, pruning and PCA. These preprocessing steps, genotype imputation, marker filtering and polygenic scoring remain outside this command. Independently computed target PCs are incompatible.

* Both tables require unique anonymous `FID`, `IID` pairs and finite `PC1` through `PC6`. Use `--pcs N` for 4 to 512 components. The reference needs a `POP` label per row. Use simple labels like A, B and C. Fit at least three groups with at least five records per group.
* Optional fitting requires Rscript and the R packages `caret` and `glmnet`. Install them in your selected R environment with `install.packages(c("caret","glmnet"))` if permitted. The CLI passes standardized reference scores and group labels to R. It sorts by FID and IID as strings before training. Use an explicit positive seed. Cross-validation and package versions can affect the selected model.
* Java-only projection needs a coefficient TSV containing one row per reference group with columns `POP`, `intercept`, `PC1` through `PC6`. Reuse the exact training reference and component order. The model must have multinomial logit coefficients fitted on the standardized, rounded PCs. Matching labels alone cannot establish this.

```sh
java -jar omicsmatic.jar genopred project --reference ref.tsv --target scores.tsv \
  --rscript Rscript --seed 7121 --out trained
java -jar omicsmatic.jar genopred project --reference ref.tsv --target qc-scores.tsv \
  --coefficients trained/coefficients.tsv --mcs-group A --out qc
```

## Interpretation

Following the [source scaling helpers](https://github.com/opain/GenoPred/blob/278467b944dc9a119d574c8b730cb76e8775627f/functions/pgs.R), Java centers each PC on the reference mean, divides by its sample SD and rounds to three decimals. Fitting follows the [GenoPred model](https://github.com/opain/GenoPred/blob/278467b944dc9a119d574c8b730cb76e8775627f/Scripts/Ancestry_identifier/Ancestry_identifier.R#L218-L298) with five-fold cross-validation on log loss. Java evaluates the multinomial softmax, rounds probabilities to three decimals, and retains every group tied at the maximum if that maximum strictly exceeds 0.95. Use `--threshold off` for all maxima or set a fraction in [0,1]. Rounded probabilities can sum slightly above or below one. Scores describe fit to the supplied panel and cannot establish a person's identity.

For the separate `--mcs-group LABEL` profile, specify five groups. Include `SEX_MISMATCH` and `EXCESS_HET` (0 or 1) and `MISSING` (fraction) in the target. The study supplies no numerical excess-heterozygosity cutoff, so provide the QC flag. Either flag or missingness **above 0.02** excludes a row before model scoring. The MCS guide describes assignments for all samples, so this profile disables the probability cutoff. A selected-group assignment passes the final PC1 rule only when the absolute z-score is **below 4**. We use the PC1 mean and sample SD of the selected, QC-passing target rows. The exact study denominator and handling of ties were unspecified. Confirm this convention before use.

* `scale.tsv`, `scaled.tsv`, `coefficients.tsv` and `probabilities.tsv` expose the reference scales, standardized target scores, fitted weights and rounded responses. R fitting also records `fit.tsv` and `fit.log`.
* `keep.tsv` contains pre-outlier assignments. **For MCS use only rows with `include=true` in `mcs.tsv`**. All original target rows have an inclusion flag and reason.
* **SKIP3** means a file or runtime was unavailable. Restore it or use verified coefficients. **FAIL2** means a check or fit failed. Inspect stderr and `WARNINGS.md`, correct invalid labels, inconsistent rows, degenerate SDs or configuration, and retry with a fresh output path. Neither status publishes assignments.

See the [synthetic comparison](literature/genopred/RESULTS.md) and [standalone verifier](literature/genopred/verify.py).
