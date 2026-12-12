# Native scikit-learn full-SVD PCA

Use `sklearn pca` to fit a principal-component analysis to a dense, finite sample-by-feature matrix. The command returns signed sample scores and feature loadings as well as the mean, singular value and variance information needed to interpret them. It runs in Java using the project's Apache Commons Math singular-value decomposition.

```sh
java -jar omicsmatic.jar sklearn pca --matrix expression.tsv.gz \
  --reference-version 1.3.2 --out full-fit
java -jar omicsmatic.jar sklearn pca --matrix prepared-coverage.tsv \
  --variance 0.8 --components 16 --reference-version 1.7.1 --out limited-fit
```

The first header cell must be `sample`. Each other column is one feature, and each row begins with its sample identifier. Input can be plain or gzip-compressed UTF-8 TSV. Both axes require distinct, nonblank identifiers. Sample and feature order, leading zeros and literal identifier strings such as `NA` are preserved. Missing and infinite numeric values require preprocessing. Record any scaling, residualization or sample exclusions before fitting.

The command centers each feature and computes a dense, unwhitened full SVD. The default retains all components up to the smaller of the sample and feature counts. `--components K` sets the maximum retained count. `--variance F` selects components until their cumulative explained variance ratio is **strictly greater** than F, where 0 < F < 1. With both options, K also limits the variance-based choice. An explicit count of zero returns empty score and loading axes and retains the feature means.

| File | Contents |
| --- | --- |
| `scores.tsv` | Input samples by retained principal components, corresponding to the original estimator’s `fit_transform`. |
| `loadings.tsv` | Input features by retained principal components. The columns correspond to the rows of scikit-learn’s `components_`. |
| `variance.tsv` | Singular value, sample explained variance and fraction of total variance for each retained PC. |
| `means.tsv` | Mean of each input feature used for centering. |
| `manifest.yaml` | Solver, reference version, shape, retained count, discarded-component noise variance and matrix digest. |

**Match the paper’s release and solver.** Version 1.3.2 uses the largest-magnitude entry on the sample side of the SVD to orient each component. Version 1.7.1 uses the feature side. A component can reverse signs across these releases while representing the same direction. This command always uses the full solver. The original automatic policy can choose a different algorithm, including covariance eigendecomposition for many tall matrices in 1.7.1. [1.3.2 source](https://github.com/scikit-learn/scikit-learn/blob/1.3.2/sklearn/decomposition/_pca.py) · [1.7.1 source](https://github.com/scikit-learn/scikit-learn/blob/1.7.1/sklearn/decomposition/_pca.py)

**Warnings and recovery.** Check `WARNINGS.md` when singular values are repeated or numerically zero. Within a tied group, the direction of an individual PC can vary between SVD backends. Compare the span of the group. Numerically tied sign pivots can also reverse the sign of an otherwise distinct component. With one observation, sample explained variances are undefined. When the total variance is numerically zero, its fractions are undefined. Exit 3 records an unavailable input. Restore the specified table and retry with a new output directory. Exit 2 records invalid data or options. Correct the input named in the warning and retry. [Independent version and edge-case controls](ORIGINAL-PCA.md)

## Whole-blood expression study

P234 fitted a separate PCA in each cluster of normalized, residualized gene-expression values. The authors used scikit-learn 1.3.2 with its default solver, then adjusted PC phenotypes for covariates. The public release provides clustered gene memberships, expression and resulting PC phenotypes. The distinction between the raw PCA and this second adjustment matters for comparing numerical values. [Whole-blood study methods and results](P234.md) · [Authors’ deposited inputs and phenotypes](https://zenodo.org/records/18320563) · [Authors’ analysis script](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/scripts/get_pcs.py)

All 883 whole-blood clusters contained 670 participants. The Java command reproduced all 1,977 signed components from the independent scikit-learn 1.3.2 fits. Across 1,324,590 scores the largest absolute difference was 1.20 × 10⁻¹⁴. Across 5,001 feature loadings it was 8.12 × 10⁻¹⁴. All 1,977 feature means agreed exactly, and the largest difference across 5,931 singular-value and variance entries was 3.56 × 10⁻¹⁵. The comparisons checked the original sign and sample, feature and component order for every cluster. [Native whole-tissue comparison](P234-NATIVE-VALIDATION.json) · [Packaged CLI tests](LOCAL-VALIDATION.json)

**Comparing to the public phenotypes requires another step.** After covariate adjustment, every deposited PC vector had unit Euclidean length. Scaling the reconstructed residuals to that length recovered all deposited scores within 3.96 × 10⁻⁸. The linked historical script scales the vectors to unit population standard deviation, which differed from the deposit by up to 10.4. Use the raw scores for a PCA implementation check and record the choice of residual scaling when comparing with the public phenotype files. [Study inputs, calculations and discrepancies](P234.md)

## Repeat the packaged tissue check

Prepare the source panels and original fits as described in the study guide. The following Linux commands compile the validation driver against the built project JAR and call the packaged subcommand for every row of the panel index. Use a fresh directory for the output and a Python environment with NumPy for the final table check.

```sh
javac -cp "$jar" -d "$classes" tools/literature/scikit-learn/PcaBatchValidation.java
java -cp "$classes:$jar" org.jlinalg.cli.PcaBatchValidation "$panels/index.tsv" "$native"
python tools/literature/scikit-learn/compare_study_pca.py --index "$panels/index.tsv" \
  --source "$original" --native "$native" --out native-comparison.json
```

The check reads the archived original scores and model statistics and verifies their hashes before each comparison. The private result archive retains the four unique native tables per cluster. All 3,532 archived members passed full readback. [Archive receipt](P234-NATIVE-ARCHIVE.json) · [Independent packaged controls](ORIGINAL-PCA-COMPARISON.json) · [Boundary cases](ORIGINAL-PCA-BOUNDARIES.json)
