# LaDDR latent phenotypes from quantified matrices

[Munro et al., P181](https://doi.org/10.1016/j.ajhg.2026.06.005) used LaDDR
to turn sets of correlated measurements into a small number of continuous
phenotypes per gene. The Java command implements regular PCA, optional
residualization against knowledge-driven phenotypes (KDPs), and projection
onto a saved model. It starts with an existing human numerical feature
matrix. Upstream quantification, functional PCA, Python pickle import,
association testing and reproduction of the study cohorts are outside its scope.

## Fit and project

```sh
java -jar omicsmatic.jar laddr fit --input training.tsv --out fitted
java -jar omicsmatic.jar laddr transform --input heldout.tsv --model fitted/model.tsv --out projected
```

Both commands read UTF-8 TSV, optionally compressed with gzip (`.gz`). Use
finite numbers and a unique column for every sample. Begin the input with
`gene_id` and `bin_id`. Sort rows lexicographically by gene ID. Keep each
bin ID unique within its gene. For example, a normalized training matrix
can contain the following rows.

```text
gene_id	bin_id	s1	s2	s3	s4	s5
G1	b1	3.2	3.1	3.5	3.6	3.9
G1	b2	4.6	4.4	4.2	4.7	4.1
G2	b1	3.4	3.0	3.4	3.5	3.6
```

Use at least two samples to fit. With one variable bin, the phenotype is
its standardized value. Use the same fitted model and bin definitions to
keep component identities comparable across cohorts. Projection aligns bins
by ID and preserves target sample order. Target values use the saved training
means, population standard deviations, PCA centers and loadings. Additional
bins are excluded from projection but still contribute to gene eligibility.

**Check the input scale.** By default, supply normalized binned measurements,
typically after depth adjustment and log transformation. For nonnegative
mean bin measurements, pass `--depths totals.tsv` with columns `sample_id`
and `total` containing one positive whole-sample total per sample. This
computes `log2(value / (total / median(total)) + 8)`. Do not apply this
transformation twice. For pooled training with separately normalized
cohorts, supply the already normalized matrix with unique sample IDs.

## Numerical choices

- The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13361010/) describes
  requiring nonzero coverage in at least half the samples. To match the
  [released code](https://github.com/PejLab/LaDDR/blob/2addf6febbeb652562630621ba09cad5b626a29d/src/laddr/coverage.py),
  both commands sum the normalized or residualized bins separately for each
  sample and count totals **strictly above the smallest sample total**.
  Require at least `floor(n * --min-expressed)` such samples, with a default
  fraction of 0.5. This differs from testing against zero when all totals
  are positive or when residuals are signed.
- Fit drops constant bins and standardizes the others with population SD.
  It centers once more before singular value decomposition. The largest
  absolute loading of a component is made positive. The default
  `--variance 0.8` retains the shortest prefix with cumulative variance
  fraction strictly greater than 0.8, following the fractional-component
  convention of scikit-learn PCA. A value of 0 or 1 disables that cutoff.
  The second limit is `--max-pcs 16`. Use 0 to remove the count limit.
  Repeated singular values, numerical null directions and tied largest
  loadings can give different bases or signs across solvers.
- Java uses a deterministic dense SVD per gene. Keep all training rows for a
  gene together. The command does not add random perturbations on solver
  failure. Plan memory for one gene and, if selected, the full KDP matrix
  and its decomposition.

### Optional residual phenotypes

```sh
java -jar omicsmatic.jar laddr fit --input training.tsv --kdp known.tsv --kdp-pcs 4 --out residual
```

Use a numerical KDP table with columns `gene_id`, `phenotype_id` and the
same sample IDs in any order. Match gene IDs exactly, including any version
suffixes. Use consistent IDs in both matrices. Combine KDP modalities into
this one table before fitting. The command uses explicit IDs directly.

The default removes four global sample PCs from the centered, unscaled KDP
matrix before dropping constant predictors. Set `--kdp-pcs 0` to disable
this adjustment. For each variable bin, fit OLS with an intercept and all
remaining same-gene predictors. Retain predictors with two-sided Student
*t* test *P* < 0.01 and refit with an intercept. Replace the bin by the
residuals. A bin with no selected predictor stays unchanged.

Projection on a residual model requires matching KDP settings. KDP
correction and regression are estimated again within the target cohort,
while the gene PCA stays fixed. The command rejects adjustment that exhausts
KDP rank and regressions without residual degrees of freedom. Check the KDP
matrix and cohort size before reducing the PC count. Inspect unmatched
genes before treating the output as residual phenotypes.

## Products and diagnostics

- `phenotypes.tsv` contains `gene_id`, `PC` and one score per sample.
  `components.tsv` reports training singular values and per-component and
  cumulative explained variance fractions, including on projection.
- `genes.tsv` reports input and retained bin counts, expression eligibility,
  matching KDP count, regressed bins, component count and exclusions.
- Fit additionally writes `model.tsv`, one row per gene, PC and retained bin.
  Keep its row order and precision intact. The model records `kdp_pcs=-1`
  for unadjusted inputs.
- **Read `analysis-status.json` and any `WARNINGS.md`.** Exit 0 can include
  excluded genes, unmatched KDPs or ambiguous components. **SKIP3** means
  an input is missing. Restore it or correct the path. **FAIL2** means the
  matrix, settings, model or numerical fit needs attention. Check the
  indicated IDs, order, values and cutoffs. If no genes survive, inspect
  variability and eligibility. Retry in a new output directory. Failures
  and skips publish no partial result tables.

## Independent verification

Use the [LaDDR v1.0.0 release](https://doi.org/10.5281/zenodo.19921613)
at commit `2addf6febbeb652562630621ba09cad5b626a29d`. Save these two
unmodified files in a writable scratch directory with their original names.

| Source | SHA-256 |
| --- | --- |
| [models.py](https://raw.githubusercontent.com/PejLab/LaDDR/2addf6febbeb652562630621ba09cad5b626a29d/src/laddr/models.py) | `d31c9a35477ad3c9fedcb0b9a2932a4cb8f60d50f419a2ccb2df9ba3a7865be2` |
| [coverage.py](https://raw.githubusercontent.com/PejLab/LaDDR/2addf6febbeb652562630621ba09cad5b626a29d/src/laddr/coverage.py) | `906b028e3149d46c41c4d2dfbc9b5570d7f522b58804a446d3750acdf1c5e0b5` |

```sh
python -I -B -X utf8 docs/literature/laddr/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out new.json
```

The offline verifier checks both hashes before executing the selected
numerical definitions from the original files. It compares signed scores,
loadings, singular values and variance ratios under default limits, held-out
projection with reversed bin order, supplied depth scaling, full PCA, and
residualization with zero or four KDP PCs. It checks gene filtering and error
statuses separately. The five deterministic controls cover 5,588 synthetic
scores. Both absolute and relative tolerances are 1e-9. No study observations
or biological performance measures enter this comparison.

The verifier records its runtime versions. The tested environment used
NumPy 2.4.4, pandas 2.3.3, SciPy 1.17.1, scikit-learn 1.8.0 and statsmodels
0.14.6. These differ from the [original environment pins](https://github.com/PejLab/LaDDR/blob/2addf6febbeb652562630621ba09cad5b626a29d/requirements.txt).
The Java commands need no Python installation.
