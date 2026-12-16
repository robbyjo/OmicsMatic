# Cross-trait polygenic score combinations

`prsmix combine` learns weights for a set of precomputed polygenic scores. Use `--mode plus` to include scores for related traits, or `--mode target` to restrict training to the target trait. Each run fits one model. Use the same split and grid for comparisons.

**Scope.** The Java implementation follows the combination and allele-weight equations in [Truong et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11019356/). The [TPMI study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) grouped traits by genetic correlation and pooled scores from five methods within each cluster. The [authors' binary-trait driver](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/5.2-MultiPRS/run_PRSmix_by_phecode.R) specifies covariates, a trait-specific score list and SNP-weight export. Its covariates include age terms, array, log record count, ten PCs and, where applicable, sex and interactions.

This is an independent implementation of a bounded statistical operation. It runs on Java alone. The original PRSmix software was neither installed nor run. Review its [separate terms](https://github.com/buutrg/PRSmix/blob/main/LICENSE) before obtaining the original. The study does not specify every underlying fit option. Package-default equivalence, the participants' score models and the published accuracy estimates remain unverified.

## Run

```sh
java -jar omicsmatic-0.4.1.jar prsmix combine \
  --input samples.tsv --screen training-screen.tsv --target T2D \
  --mode plus --family binomial --covariates age,sex,PC1,PC2 \
  --alpha 0.5 --lambdas 0.3,0.1,0.04,0.02,0.01,0.005,0.002,0.001 \
  --effects effects.tsv --out combined
```

The names, covariates and penalty settings illustrate the interface. Choose these before examining validation outcomes. The JAR must be built from source containing this command.

### Inputs

Supply tab-separated tables with exact headers. Text and gzip-compressed text are supported. These fragments illustrate the schemas. The complete [synthetic comparison](literature/prsmix/verify.R) generates 600 records.

1. **Samples.** Supply `sample_id`, `fold`, `response`, one named column per candidate score and all declared covariates. Each ID occurs once. Folds 1 through 5 comprise training. Fold 0 is independent validation. Use 0 and 1 for binomial outcomes or a varying numeric outcome with `--family gaussian`. Both classes must be represented in binary validation, with sufficient cases and controls in every training fit. Prepare numeric contrasts for categorical covariates and any interaction terms in advance. Omit `--covariates` to run without adjustment.
2. **Screen.** Supply one record per candidate, naming its original trait. Use power and statistical significance computed externally on the training data alone. No validation outcomes should enter these values, the cluster definitions or any score weights. Include the target trait in the screen. Selection requires power **greater than 0.95** and P **at most 0.05**. The command does not estimate power, select the genetic cluster or estimate discovery weights.
3. **Effects (optional).** Use a sparse table of unstandardized original additive effects with unique variant–score keys, consistently oriented to the same allele pair per variant. A missing combination contributes zero. Every selected score needs at least one effect. Use one genome build and distinct uppercase A/C/G/T allele strings. Harmonize before calling. Effect projection assumes input scores are allele-dosage sums on the same scale. For example, weights for score averages must first account for their denominators.

```text
sample_id	fold	response	T2D_1	T2D_2	BMI_1	age	sex	PC1	PC2
s1	1	0	0.15	0.05	0.02	48	1	0.002	0.007
s2	0	1	0.30	0.03	0.04	51	0	0.009	0.002
```

```text
score	trait	power	p
T2D_1	T2D	0.99	0.006
T2D_2	T2D	0.98	0.002
BMI_1	BMI	0.96	0.03
```

```text
variant	effect_allele	other_allele	score	beta
v1	A	C	T2D_1	0.15
v1	A	C	BMI_1	0.02
v2	G	T	T2D_2	0.025
```

### Fit and products

The project’s Java glmnet solver fits an intercept and penalizes all included predictors, including covariates. Use `--alpha` between 0 and 1 and a strictly decreasing grid of at least two positive penalties. Training means and sample SDs standardize inputs. The solver also applies its own training-fold standardization. Fivefold cross-validation selects the minimum mean binomial deviance or Gaussian squared loss, retaining the largest lambda on an exact tie. This is conditional on the supplied training screen. Use fold 0 for assessment.

| Product | Contents |
| --- | --- |
| `screen.tsv` | Input statistics and each selection decision |
| `cv.tsv` | Mean held-out training loss and SE by lambda |
| `weights.tsv` | Training means, sample SDs, coefficients on standardized and original scales |
| `fit.tsv` | Chosen penalty, intercepts and validation metrics for genetic score and full predictor |
| `heldout.tsv` | Fold 0 outcome, combined genetic score, full linear predictor and response-scale prediction |
| `variants.tsv` | Combined per-allele coefficients when effects were supplied |

A raw score weight is its standardized coefficient divided by its training SD. Multiply each original SNP effect by the corresponding raw score weight and add across scores. The genetic score excludes the intercept and covariates. The full linear predictor adds the adjusted intercept and covariate contributions. Use the logistic transform for the binomial prediction. Validation reports tie-aware AUC for binary traits and squared Pearson correlation for quantitative traits. A constant quantitative prediction has undefined correlation and is reported as `NA`. Liability-scale and incremental R² and inferential tests are outside this implementation.

**SKIP3** indicates a missing file. Restore it and retry. **FAIL2** indicates a data or fit error. Check score names, folds, training variation, grid ordering, allele harmonization and duplicate IDs. Inspect `WARNINGS.md` even on success, especially for zero genetic weights and absence of eligible secondary scores. Always retry with a new destination. Treat the validation table as individual-level data.

## Reference comparison

Run the [verifier](literature/prsmix/verify.R) with R and glmnet 5.2 to compare four synthetic configurations against direct `cv.glmnet` and independent variant-level reconstruction. The method publication identifies glmnet 4.1. The version difference is recorded in the [comparison summary](literature/prsmix/VALIDATION.json).

```sh
Rscript --vanilla docs/literature/prsmix/verify.R build/cli/omicsmatic-0.4.1.jar
```
