# Human family, heritability and expression models

All examples assume a JAR built from this source revision. Use a new output directory for every run. Inspect `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md` before interpreting estimates. The six operations below use prepared data. The checks use synthetic data or public software examples. None reproduce participant-level analyses.

**SKIP3** means a required file, executable or platform is unavailable. Restore the indicated input or install the specified dependency where permitted, then retry. **FAIL2** means an input check or an execution check failed. Correct the reported problem first. No scientific output is admitted on either path. A completed result with warnings still needs review.

| Catalog | Command | Scope |
|---|---|---|
| R015 | [cotwas](cotwas.md) | Association tests of prepared predictors within sites and across sites |
| R015 | [epixcan train](#epixcan) | Final weighted four-fold cis expression fit |
| R023 | [snipar ibd](snipar.md) | Estimate and summarize autosomal sibling IBD from PLINK and KING files |
| R037 | [h2gene partition](#h2gene) | Partition posterior effect samples across overlapping intervals |
| R037 | [sbayess fit](#sbayess) | Run original GCTB 2.5.5 and audit posterior parameter and marker output |
| R039 | [genopred project](genopred.md) | Project shared-basis PC scores using supplied coefficients and apply the cohort filter. Optional model training uses R. |

## h2gene

```sh
java -jar omicsmatic-0.4.1.jar h2gene partition --variants variants.tsv --ld ld.tsv \
  --draws draws.tsv --genes genes.tsv --out locus
```

Use one fine-mapped locus, assembly and chromosome. Supply UTF-8 TSVs with these headers.

* `variants.tsv` has unique `variant` and positive integer `position`.
* `ld.tsv` starts with `variant`. The remaining column names and row IDs are the variant IDs. Supply a symmetric, positive semidefinite, signed in-sample correlation matrix with diagonal 1. The dense matrix check suits individual loci.
* `draws.tsv` starts with a unique `draw`, followed by the variant IDs. Supply at least two aligned posterior effect vectors on the standardized scale, with zero for absent effects. Use the SuSiE posterior draws themselves. PIPs and marginal coefficients cannot replace them.
* `genes.tsv` contains unique `gene`, inclusive `start` and `end`. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) expands each gene body by 10 kb. Use the default for gene bodies or `--flank 0` for prepared intervals as in the [released script](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/4.4-GeneHeritability/H2Gene.R). Select the regions, apply the significance screen and fit SuSiE upstream.

Java aligns by ID. For each draw and gene it evaluates the within-gene quadratic form of effects and LD and counts nonzero effects. `samples.tsv` retains both values. `genes.tsv` reports means, sample SD of heritability and the number of included variants. Empty intervals yield zero with a warning. Overlapping masks may share signal, so summing estimates can double count. The comparison uses the [original h2gene function](https://github.com/bogdanlab/h2gene/blob/f70970f82f007196a9307ca2f81bc37f514b628d/R/h2gene.R) on identical draws.

## EpiXcan

```sh
java -jar omicsmatic-0.4.1.jar epixcan train --samples samples.tsv --priors priors.tsv \
  --start 2000000 --end 2000000 --max-weight 4.69 \
  --lambdas 1,.5,.25,.12,.08,.04,.02,.01,.005,.001 --out expression
```

Use one gene on one chromosome. Provide covariate-adjusted expression in the `response` field after `sample_id` and `fold` (1–4), followed by one effect-allele dosage column per variant. Match columns by ID to `variant, position, ref, effect, prior` in the tab-separated annotation table. Positions and gene endpoints are inclusive. Use one annotation row per variant and the full tissue annotation maximum. An unmatched prior (`.`) or negative value gets zero prior with a warning.

Java retains variants within 1 Mb of the gene with mean dosage strictly between 0 and 2. It standardizes expression by the sample SD, calculates the study's nonlinear factors, normalizes them to mean one for fitting and uses Gaussian elastic net with alpha 0.5. The first minimum held-out MSE on the supplied descending grid selects the model. The [study workflow](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/training_helper_functions_EpiXcan.R) uses an automatic glmnet path. Use fixed folds and a fixed grid for comparisons. Generating epigenomic priors, nested performance estimation and automatic path generation are outside this command.

`cv.tsv` gives losses, `weights.tsv` lists all retained markers including zero coefficients, and `model.tsv` records intercept and scaling. `predictions.tsv` reports held-out and full-fit values in standardized units. To return to input units, multiply by the saved expression SD and add the mean. Lambda selection uses the same folds, so these predictions do not measure independent replication.

## SBayesS

```sh
java -jar omicsmatic-0.4.1.jar sbayess fit --gctb /opt/gctb/gctb \
  --ldm panel.ldm.full --summary trait.ma --out chain-1 --seed 42
```

Install [GCTB 2.5.5 for Linux x86_64](https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.5.5_Linux.zip) where permitted. The executable SHA-256 must be `649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346`. This is a tested provider for R037's heritability sensitivity analysis ([supplement, Fig. S20](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM1_ESM.docx)). The authors' exact installation and chain settings are unknown.

Use matching GCTB full LD `.info` and `.bin` files from the same release, with a complete summary table in `SNP A1 A2 freq b se p N` order. Supply autosomal integer positions, aligned alleles and matching frequency conventions. Java checks dimensions, finite correlations, diagonal, allele order and marker coverage. Supply a population-matched reference and verify its suitability independently. The adapter uses `--sbayes S` with configurable `--chain-length`, `--burn-in`, `--seed` and `--timeout` in seconds. Default settings are 10,000 iterations, 2,000 burn-in, seed 42 and 86,400 seconds.

Review `parameters.tsv`, source `fit.parRes`, `fit.snpRes`, `engine.log` and any `fit.skepticalSNPs`. The adapter preserves GCTB's zeroed effects. **Check convergence across independent chains** before reporting heritability, polygenicity or selection estimates. A successful process alone cannot establish convergence. This full-matrix mode suits manageable panels. It does not qualify historical GCTB 2.0 runs, sparse LD or other GCTB models.

## Verification

The [comparison record](literature/gwas-models-family/comparison.json) identifies the source scripts, test settings and tolerances. The [verification instructions](literature/gwas-models-family/README.md) cover the synthetic regression tests. Each linked command guide describes its own study-specific assumptions.
