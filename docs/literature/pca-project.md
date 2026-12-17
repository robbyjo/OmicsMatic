# Fit a reference PCA and project additional observations

Use `pca-project` on a complete numeric table. Java fits the reference once. New rows use that same center, scale and set of axes. They do not change each other's coordinates. Each command needs a fresh output directory.

**If an analysis stops, read WARNINGS.md and analysis-status.json.**

* **SKIP3** means an input was unavailable. Restore the named file, check read access and retry in a new directory. The analysis commands need only the Java package.
* **FAIL2** means the input, options or numerical assumptions failed. Check for missing cells, repeated identifiers, nonpositive scales, rank loss and mismatched axes. Use the spectrum and loadings from the same fit. If a retained axis is indistinguishable from a discarded one or the alignment is singular, review the component count and input precision. Do not treat a diagnostic directory as a score table.

## Quick start

Use tab-separated UTF-8 files with a header. The first column is a unique, nonempty `id`. All other columns are uniquely named finite numeric features. Both tables need exactly the same features in the same units. The command reorders target features by name with a warning. It does no imputation.

```sh
java -jar omicsmatic.jar pca-project fit --input training.tsv --components 7 --scaling standard --out reference
java -jar omicsmatic.jar pca-project project --input target.tsv --loadings reference/loadings.tsv --spectrum reference/spectrum.tsv --out projected
java -jar omicsmatic.jar pca-project adjust --input projected/scores.tsv --spectrum reference/spectrum.tsv --out replay
java -jar omicsmatic.jar pca-project product --input target.tsv --loadings weights.tsv --out weighted
```

Replace `omicsmatic.jar` with the path to your executable JAR. Run `pca-project --help` for syntax. To see study usage, run `omics-catalog search --id bigsnpr --out bigsnpr-records` or search for `bigstatsr`.

### Reference files

The dense fit computes a full singular value decomposition and keeps the requested leading components. Allow memory for the input, the scaled matrix, factors and solver workspace. For larger reference sets, supply a precomputed model to `project`. The target modes retain the weights and track unique identifiers while reading one row at a time.

* `standard` subtracts each reference mean and divides by the sample standard deviation. This is the default. `center` only subtracts the mean. `none` uses the original matrix.
* `binomial` requires inputs between 0 and 2. For column mean m it divides the centered column by sqrt(m × (1 − m/2)). Check this range on target data, too. The weights file contains the numerical transform and carries no units or scale type.
* `loadings.tsv` starts with `feature`, `center`, `scale`, followed by `PC1`, `PC2`, and so on. Supply positive scales and orthonormal axes at full precision. Each axis has a positive largest absolute loading, using the first in a tie. Other implementations may flip signs or rotate tied axes.
* `spectrum.tsv` lists `component`, descending positive `singular` values and an optional `proportion`. Supply singular values directly. The proportion is the squared singular value divided by the full sum of squares after scaling. It is descriptive and does not enter projection.
* `reference.tsv` holds the reference scores U D in input order.

### Target files and checks

* `scores.tsv` gives `id`, `norm2` and the ordinary scores. For a scaled target row z and loading matrix V, the scores are zV. **Use the squared norm of the full z for norm2.** Summing squares of the retained scores loses the residual and can change the result.
* `oadp.tsv` contains one adjusted row per target. For each row, augment the diagonal of squared reference singular values with the full norm squared and cross terms equal to each score times its singular value. Retain the leading axes of this symmetric matrix and align them to the reference with a scaled orthogonal Procrustes fit. This is the online augmentation, decomposition and Procrustes (OADP) step.
* `diagnostics.tsv` reports the Procrustes multiplier `rho`, the eigenvalue gap at the retention boundary divided by the largest eigenvalue, and the smallest-to-largest singular value ratio of the alignment matrix. Small gaps and ratios indicate unstable alignment. The command rejects a gap or ratio at or below 64 × (K + 1) times machine epsilon.
* `adjust` takes the saved ordinary scores and corresponding spectrum. Confirm the fit identity yourself. The program checks axis names, ordering and numerical consistency. A matching header cannot establish that files came from the same reference.
* `product` uses the loading layout with arbitrary coefficient columns after `scale`. Reserve `id` and `norm2` for the output. This computes a centered and scaled matrix product and writes `scores.tsv`. No PCA or alignment is needed.

## Evidence and limits

[P116](https://doi.org/10.1038/s41588-025-02398-6) used seven reference components and OADP for additional participants. Its original coordinates were unavailable for this comparison. P074 lists bigstatsr with bigsnpr for LDpred2 without naming a matrix routine. P125 and P128 describe score methods. The checks below establish numerical package operations only. They do not reproduce the studies, LDpred2 model training, file-backed R objects or an entire package. See the separate `ldpred2-tools` command for that workflow.

The [offline verifier](pca-project/verify.py) pins the example and three reviewed source files by SHA-256 and URL in `sources()`. Save these four files under the indicated names in a local directory. The [R script](pca-project/reference.R) runs the installed packages and records their versions. Python 3.11 or later, R with bigsnpr, bigstatsr and bigutilsr, and the Java JAR are needed only for comparison.

```sh
python docs/literature/pca-project/verify.py --source example-files --jar omicsmatic.jar --out check.json
```

On Windows with R 4.6.1, bigsnpr 1.12.21, bigstatsr 1.6.2 and bigutilsr 0.3.11, the test used all 4,542 columns of the public three-pops example. The first 400 rows defined the binomial scaling and seven components. The other 117 were held out. Tests compared `big_SVD`, `big_prodMat`, `snp_projectSelfPCA` and `pca_OADP_proj` with fixed and independently fitted axes. Only the axis signs were aligned. All 47,553 numerical values agreed within 3.02 × 10⁻¹⁰ absolute error on this run. Both OADP replays reproduced the adjusted coordinates and diagnostic files byte for byte. R reported local startup locale and package build-version warnings. The numerical checks passed.

See the [projection source](https://github.com/cran/bigutilsr/blob/1174e2e7615caf1e2c3da52f453d525f949bb3cc/R/pca-project.R), [bigsnpr documentation](https://privefl.github.io/bigsnpr/reference/bed_projectSelfPCA.html) and [bigstatsr](https://privefl.github.io/bigstatsr/).
