# Fine-map one GWAS locus with SuSiE RSS in Java

Use `susie-tools rss-fit` for standardized summary statistics with known sample size and signed linkage disequilibrium (LD). The command estimates single-effect posterior probabilities and returns variant inclusion probabilities (PIPs) and credible sets. It uses Java 17 or later. For individual genotypes, alternative residual-variance models, or exact historical package execution, use the [R workflow](../vignettes/susie-tools.md).

**Check the allele direction, genome build, sample size, ancestry and LD panel first.** The software checks identifiers and numeric structure. It cannot infer whether the same allele is coded positively in both sources. Run the [RSS diagnostic](susie-rss-diagnostics.md) before interpreting a fit. No variants are flipped, excluded or imputed automatically.

## Fit a locus

Use a new output directory for each command. `N` represents the number of samples used to compute the statistics. The example below uses 500 samples and allows at most two effects.

```sh
java -Xmx2g -jar omicsmatic-0.4.1.jar susie-tools rss-fit --variants variants.tsv --ld ld.tsv --sample-size 500 --effects 2 --out fit
```

For a small example, save these two tab-separated files. The weights are illustrative. Remove the last column of the first file for uniform priors.

**variants.tsv**

```tsv
variant_id	z	prior_weight
v1	7	3
v2	-5.7	1
v3	0.1	1
```

**ld.tsv**

```tsv
variant_id	v1	v2	v3
v1	1	-0.85	0
v2	-0.85	1	0
v3	0	0	1
```

* Supply 2–5,000 unique variants. Use exact UTF-8 TSV headers. The supported summary columns are `variant_id` and `z`, or `variant_id`, `beta` and `standard_error`. The second form computes z as beta divided by a positive standard error. Append `prior_weight` to either form if needed. Text files can be gzipped.
* Both LD axes must match the summary order exactly. Use a square signed correlation matrix, with unit diagonal and symmetry to 1e-12. For roundoff within this tolerance the lower triangle controls. A minimum eigenvalue below −1e−8 fails the fit. Singular panels are allowed with a warning. No eigenvalues are truncated.
* For PLINK 2, use `--ld-format plink2 --ld panel.unphased.vcor1.bin` with its adjacent `.bin.vars` ID list. Supply a square little-endian float64 matrix of signed unphased correlations. Never substitute squared correlations.
* An explicit `NA` z fails by default. Use `--missing-z zero` only when intentionally applying the R missing-score convention. Review the warning and input file. A missing score carries different information from an observed zero.

## Choose the model

| Option | Default | Interpretation |
| --- | ---: | --- |
| `--sample-size` | required | One finite sample size greater than 2 for this locus |
| `--effects` | 10 | Maximum single effects, capped at the number of variants |
| `--prior-variance` | 0.2 | Initial scaled variance between 0 and 1 inclusive |
| `--estimate-prior` | optim | Estimate each effect variance by marginal likelihood, or use `fixed` to retain the supplied value |
| `--coverage` | 0.95 | Target mass per effect, strictly between 0 and 1 |
| `--min-abs-corr` | 0.5 | Inclusive minimum absolute pairwise correlation for a credible set |
| `--tol` | 0.001 | Stop when the increase in the evidence lower bound (ELBO) falls below this positive value |
| `--max-iterations` | 100 | Iteration limit. Nonconvergence fails without publishing fit tables |

The [susieR 0.14.2 RSS model](https://github.com/cran/susieR/blob/0.14.2/R/susie_rss.R) rescales each z by the square root of `(N − 1) / (z² + N − 2)`. It uses `(N − 1) × LD` and fixes residual variance at one here. Iterative Bayesian stepwise selection updates one effect at a time, removing its previous contribution before the next regression. The optimized mode searches the log-variance interval [−30, 15], compares the previous estimate and tests zero variance. Inspect the ELBO trace if the final objective decreases.

**Variant weights and effect variance are separate parameters.** Weights influence where an effect occurs. Use nonnegative finite weights with a positive finite total. The original regression adds the square root of machine epsilon to every normalized weight, so zeros can still receive posterior probability. For a genuine exclusion, remove the variant consistently from both axes of LD and the summary table. Effect variance controls how large an effect is expected to be.

## Read the outputs

Read `analysis-status.json` and any `WARNINGS.md` first. **SKIP3** means restore the named missing file or skip the locus. **FAIL2** means correct the reported input, LD, memory or convergence problem and retry in a new directory. An unconverged fit has no reportable values. Use `manifest.yaml` to check hashes, settings and any missing scores or LD rounding.

| File | Contents |
| --- | --- |
| `pip.tsv` | Variant PIP and posterior mean on the standardized scale, in input order |
| `effects.tsv` | Variance V and model log Bayes factor for each effect |
| `posterior.tsv` | Per effect and variant, assignment probability alpha, conditional mean mu, conditional second moment mu2 and log Bayes factor |
| `elbo.tsv` | Objective after each complete iteration |
| `sets.tsv` | Set ordinal, effect, package-reported coverage, minimum, mean and median absolute LD, and actual member mass |
| `members.tsv` | One row per retained set member. Join on both set and effect |

Set, effect and iteration numbers start at one. PIP combines all effects with V above 1e−9, including effects whose sets fail purity. The set builder takes variants in descending alpha order, breaking ties in input order, until coverage is reached. It removes duplicate member lists, filters inactive and low-purity sets and ranks survivors by decreasing minimum absolute correlation. Purity uses every pair, equivalent to `n_purity=Inf` in R. A singleton has purity one. The default R sampling limit of 100 members can give different values for larger sets.

**Use `member_mass` for the probability assigned to the retained members.** In susieR 0.14.2 an earlier set removed by purity filtering can change which coverage is reported for a surviving set. The Java table retains the package value in `coverage` for traceability and warns about discrepancies. An empty set list can reflect the filters even when variants show evidence of association.

## Relationship to the catalog

The [26 paper records](susie-rss-papers.tsv) include several designs. They do not all use the same RSS model.

* [R042](https://doi.org/10.1038/s41586-026-10532-5) reports susieR 0.14.2, RSS, uniform variant priors and a scaled prior variance of 0.1. Omit `prior_weight` and supply `--prior-variance 0.1`. The reference test uses independent signed LD and sample size. The study's in-sample UK Biobank panel and phenotype data are not included.
* [P168](https://doi.org/10.1038/s41588-026-02697-6) used version 0.14.2 and a separate model-selection step comparing lead variants across different numbers of effects. A single fit does not apply that selection. [R038](https://doi.org/10.1038/s41586-025-09720-6) records the version in its reporting summary.
* [P092](https://doi.org/10.1038/s41588-026-02755-z) used uniform priors with different European panels. [P090](https://doi.org/10.1038/s41588-024-01952-y) and [P169](https://doi.org/10.1038/s41588-024-01900-w) used functional priors. Provide independently calculated and aligned weights. These papers used older software versions.
* The [R045 analysis script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/GWAS/Finemap/finemap_susie.R#L198-L219) compares ordinary and weighted fits with N = 186,689 and five effects. It adjusts LD before fitting and uses half of one minus the original adjustment parameter for the minimum correlation. The two simulations use 0.1 for that parameter and 0.45 for the cutoff. This command does not estimate or apply that LD adjustment.

## Reproduce the package comparison

Use [reference_fit.R](../../tools/literature/susie_rss/reference_fit.R) with susieR 0.14.2 and coloc 5.2.3, then [compare_fit.py](../../tools/literature/susie_rss/compare_fit.py) with Python 3. If the original packages cannot be installed or restored, skip the comparison and leave it unverified. They are unnecessary for the Java command.

```sh
Rscript --vanilla tools/literature/susie_rss/reference_fit.R reference
python3 tools/literature/susie_rss/compare_fit.py --jar omicsmatic-0.4.1.jar --reference reference --out checks
```

The [comparison record](susie-rss-fit/RESULTS.json) covers 14 fits, 3,088 variant rows and 29,802 component-by-variant rows. All phenotypes are simulated. Chromosome 8 and 19 windows use the original genotype matrices from the susieR package examples. Also tested were singular LD, ties, fixed and optimized variance, nonuniform weights, zero weights, a null example and a purity exclusion. The checks compare row counts, identifiers, ordering, membership and iteration counts exactly. Numeric tolerances use absolute error divided by the larger of one and the absolute reference value. The limits are 1e−8 for PIP and coverage, 1e−12 for purity, 1e−6 for per-variant log Bayes factors and 1e−7 for other numeric fields.
