# Prepare LTPI covariance matrices from LDSC results

Use `ltpi covariance` to construct the genetic and environmental matrices used by [LTPI](README.md). The command runs locally in Java on summary estimates. Its outputs can feed auxiliary trait selection and quantitative refinement without subject-level records at this step.

**Read `WARNINGS.md` and `spectrum.tsv` before fitting a model.** A complete set of pairwise estimates can still give an indefinite matrix. Review ancestry, sample overlap, allele orientation, trait scales and estimation uncertainty. An intercept can include correlation from shared participants and confounding. The environmental component below is a model proxy.

## Choose the input

### Native LDSC batches

Use the [heritability batch](../ldsc-h2-batch.md) and [correlation batch](../ldsc-batch.md) on the same intended trait panel. Use matching summary versions and LD references. Set sample and population prevalences in the heritability run for binary traits. Review the per-trait and pair admission reports before conversion.

```sh
java -jar omicsmatic.jar ltpi covariance --pi TARGET --h2 h2/estimates.tsv --rg-dir rg --out matrices
```

The trait table supplies the final `h2` and its `scale`. The reader matches the three files in `rg` by pair number and ordered trait names, independent of row order.

| File | What is checked |
| --- | --- |
| `pairs.tsv` | The row must be OK. Its cross-trait intercept setting must be `free`. A fixed zero is an assumption. |
| `correlations.tsv` | The pair must have an admitted `rg`. |
| `diagnostics.tsv` | Status must be OK. The raw correlation must match the admitted value. Here `gcov_intercept` is the **fitted** value. |

The fitted covariance slope, univariate intercepts, bias-corrected correlation and pair-specific heritabilities do not replace these inputs. Check SNP intersections, exclusions and precision in the original reports. Separate single-trait fits can use different SNP sets from the paired fits.

### Named estimates

Provide a tab-separated heritability file with one row per trait, including the target. Use `liability` for binary traits and `observed` for standardized quantitative traits. The command accepts estimates on the requested scale. It cannot infer a prevalence or correct an observed-scale disease heritability.

```tsv
trait	h2	scale
A	0.25	observed
TARGET	0.36	liability
B	0.64	observed
```

Supply a complete pair table. These values are illustrative.

```tsv
trait1	trait2	rg	gcov_intercept
TARGET	A	0.30	-0.15
B	TARGET	-0.40	0.25
A	B	-0.10	0.20
```

```sh
java -jar omicsmatic.jar ltpi covariance --pi TARGET --h2 h2.tsv --pairs pairs.tsv --out matrices
```

The reader also accepts a standalone, tab- or whitespace-separated [LDSC results table](https://github.com/bulik/ldsc/blob/2fdeeb3b44379408794154993dbd6101b8946b7e/ldscore/sumstats.py#L448-L474) with `p1 p2 rg gcov_int` and additional fields. Extract just the header and rows. The univariate columns describe the second trait, so a separate named h² table is still required. Match labels exactly, including leading zeros. Keep each name a single token. Include every unordered pair once. Confirm all fits were admitted with free cross-trait intercepts before using an external table.

### Joint covariance and intercept matrices

Use the unstandardized genetic matrix S and the matching intercept matrix I from [multivariate LDSC](../multivariate-ldsc.md). Each has a leading `id` header and row labels that follow its own column order. Their trait sets must match. The command aligns the two matrices by name, preserves S, and takes the off-diagonal entries of I as the pairwise proxies. The original diagonal of I is recorded separately. Do not substitute a standardized genetic correlation matrix, sampling covariance V or residual covariance.

```sh
java -jar omicsmatic.jar ltpi covariance --pi TARGET --s joint/S.tsv --i joint/I.tsv --out matrices
```

## Interpret the output

For trait i, let hᵢ denote the **heritability estimate h²**, already on the appropriate scale. The [P147 liability model](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/#Sec24) and [environmental estimator](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/#Sec29) give the following quantities.

| File | Diagonal | Distinct traits i and j |
| --- | --- | --- |
| `gencov.tsv` | hᵢ | rᵍᵢⱼ √hᵢ √hⱼ, or the supplied Sᵢⱼ |
| `envcov.tsv` | 1 − hᵢ | bivariate intercept × √(1 − hᵢ) √(1 − hⱼ) |
| `total.tsv` | 1 | sum of the two components |

For TARGET and A above the genetic covariance is 0.09, while the environmental covariance is approximately −0.103923. The intercept is used directly as in P147. Do not infer a phenotype correlation or rescale by an unknown overlap fraction. See the [LDSC model](https://github.com/bulik/ldsc/blob/2fdeeb3b44379408794154993dbd6101b8946b7e/ldscore/regressions.py#L639-L644).

All three matrices have a header and no row labels. The target comes first. Remaining traits retain their order from the heritability file or S. Review `traits.tsv` for diagonal components and `pairs.tsv` for the matched off-diagonal values. In joint mode, scale is recorded as supplied and a derived correlation with zero denominator is NA. Input hashes are in `manifest.yaml`.

**Indefinite or nearly singular matrices need review.** Each spectrum row gives both extreme eigenvalues and a tolerance of 32 times the dimension times the floating-point spacing at the largest absolute eigenvalue. A minimum below the negative tolerance is indefinite. A magnitude within tolerance flags a singular or nearly singular result. This step preserves the raw matrices. Check labels, redundant traits and estimates before any downstream regularization. The [quantitative command](NATIVE.md) has its own documented numerical behavior.

After review, pass the genetic matrix to `ltpi select --gencov matrices/gencov.tsv --pi TARGET --out selected`. Pass **both** `--gencov matrices/gencov.tsv --envcov matrices/envcov.tsv` to the quantitative step with its phenotype file and binary output prefix. Omitting the latter uses diagonal environmental covariance instead.

**SKIP3** means a required input is unavailable. Restore the indicated file and retry in a new output directory. **FAIL2** means a malformed table, unmatched or missing pair, invalid constraint, nonfinite estimate, heritability outside [0,1], out-of-range correlation proxy or incompatible covariance prevented conversion. Resolve the original estimate or revise the panel explicitly. No partial matrices are published.

## Reproduce the independent checks

The [comparison script](../../../tools/literature/ltpi_covariance/verify.py) checks the source bytes, evaluates the formulas in [base R](../../../tools/literature/ltpi_covariance/reference.R), calls the unmodified LTPI v1.0 `envcov_QC` helper on a unit-diagonal correlation matrix, and checks spectra with NumPy. The helper validates the scaling step. Use Python 3 with NumPy, pandas and openpyxl, Rscript, and the built JAR. Supply these three files under the indicated names.

- [P147.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597826.1/41588_2025_2370_MOESM4_ESM.xlsx) supplies 63 heritabilities from Supplementary Data Table 1. The 1,953 pair inputs in the positive control are synthetic. An empty pair table also tests rejection. The complete study intercepts remain unavailable.
- [P035.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx) supplies the published [14-trait panel](https://doi.org/10.1038/s41586-025-09820-3). The 91 correlations and intercepts are available. One genetic covariance, ASD–AUD, is reported as a bound. Two joint checks separately omit AUD or ASD. The genetic matrix from rounded correlations has minimum eigenvalue about −0.002029. Both 13-trait genetic matrices are also indefinite. These are input checks, with no P035 liability analysis.
- [LTPI-main.zip](https://zenodo.org/records/14531633/files/LTPI-main.zip) supplies the original MIT-licensed code and two example genetic matrices. The checks use synthetic intercepts and synthetic phenotype inputs for the downstream calculations.

The original [GLGC HDL and triglyceride comparison](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) supplies a separate signed control from the project's recorded `rgfree` fit. The recovered genetic covariance is −0.1526977674. A final [synthetic example](../../../tools/literature/ltpi_covariance/batch.py) runs both native LDSC batches on 6,000 SNPs. Its small panel exercises the interface and is unsuitable for study inference.

```sh
python tools/literature/ltpi_covariance/verify.py --java /path/to/java --jar omicsmatic.jar \
  --rscript /path/to/Rscript --inputs references --out check
```

All eight panels gave 13,602 matrix entries per package. Maximum absolute differences were below 3 × 10⁻¹⁶ against R and 2 × 10⁻¹⁶ for the environmental matrices against LTPI. See [results and scope](COVARIANCE-RESULTS.json). These numerical checks do not reproduce participant-level P147 analyses.
