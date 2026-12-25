# Fit differential expression models with limma in Java

Use `limma-tools fit` to estimate contrasts for continuous measurements with a shared numeric design. The command implements nonrobust, common-residual-df inference from limma 3.68.5. For published P values and signed effects use [decide](#classify-existing-results). Neither command needs R. The older `limma-tools --request` interface remains available for the [original R workflows](LIMMA_WORKFLOWS.md).

**Keep the complete feature family.** Estimating the variance prior or adjusting P values on selected hits changes the analysis. Use log expression, log intensities or another continuous scale chosen for the model. Convert raw read counts with [voom](voom-native.md) first when appropriate. Supply its `logcpm.tsv` as expression and `weights.tsv` as precision weights, with the same design and sample order. Use the unadjusted response for the fit.

## A paired comparison

Save these three tab-separated UTF-8 files as `expression.tsv`, `design.tsv` and `contrasts.tsv`. The example has three pairs and six illustrative features. A positive coefficient means higher values at follow-up.

```tsv
feature	p1_pre	p1_post	p2_pre	p2_post	p3_pre	p3_post
g1	4.2	5.8	3	5	5.2	7.1
g2	1	2	1.7	1	3.1	2.9
g3	7	5	8	6	7.1	5.8
g4	2.3	2.4	3.6	3.1	4	4
g5	6	5	7	9	3	4.5
g6	-1.1	-0.4	1.1	0.3	-0.5	0.4
```

```tsv
sample	pair1	pair2	pair3	post
p1_pre	1	0	0	0
p1_post	1	0	0	1
p2_pre	0	1	0	0
p2_post	0	1	0	1
p3_pre	0	0	1	0
p3_post	0	0	1	1
```

```tsv
term	change
pair1	0
pair2	0
pair3	0
post	1
```

```sh
java -jar omicsmatic.jar limma-tools fit --expression expression.tsv --design design.tsv --contrasts contrasts.tsv --out paired
java -jar omicsmatic.jar limma-tools fit --expression expression.tsv --design design.tsv --contrasts contrasts.tsv --test treat --lfc 0.5849625007211562 --out threshold
```

The fitted change for g1 is the mean of three differences, about 1.8333. The first command tests zero effect. The second tests the interval up to a 1.5-fold change in either direction on the log₂ scale. It sums both tail probabilities and sets the signed TREAT statistic to zero inside the interval. It does not compute log odds or a joint F test.

## Fit options and interpretation

- Provide `--design` with one row per sample in expression column order. Include the intercept if needed. Use independent columns and leave positive residual degrees of freedom. For paired observations, use fixed subject indicators or [supply subject blocks](limma-block.md) to fit an exchangeable correlation. All values must be finite. Missing observations, robust moderation, more general correlation structures and feature-specific residual degrees of freedom are outside this command.
- Optional `--weights` has the same row IDs and sample columns as expression. Values must be positive. Optional `--contrasts` has one row per design term in order and independent columns for the hypotheses. If omitted, all terms including the intercept participate in the joint test. Use a contrast matrix to select a subset.
- **Weighted contrasts can be approximate.** As in [contrasts.fit](https://github.com/bioc/limma/blob/RELEASE_3_23/R/contrasts.R), feature-specific standard errors use a shared design correlation. For a nonorthogonal design, check a contrast by reparameterizing it as a directly fitted coefficient. Weighted joint tests also use the common correlation.
- `--trend true` estimates the variance trend against each feature’s average input using the natural spline in [fitFDist](https://github.com/bioc/limma/blob/RELEASE_3_23/R/fitFDist.R). The default is false. The [common-df branch](https://github.com/bioc/limma/blob/RELEASE_3_23/R/squeezeVar.R) uses all features. Fewer than three rows retain the original variances. Review warnings for offsets applied when estimating the prior.
- `--test ebayes` is the default. The [coefficient prior](https://github.com/bioc/limma/blob/RELEASE_3_23/R/ebayes.R) uses proportion 0.01 and standard deviation limits 0.1 and 4. The moderated t df cannot exceed pooled residual df. [Joint F tests](https://github.com/bioc/limma/blob/RELEASE_3_23/R/decidetests.R) use residual plus prior df without this cap. An infinite prior df is meaningful. Eigenvalues at or below 10⁻⁸ times the largest are excluded.
- For [TREAT](https://github.com/bioc/limma/blob/RELEASE_3_23/R/treat.R) specify `--test treat --lfc NUMBER` with an absolute threshold in coefficient units. The conventional two-tail method is used.

`results.tsv` contains one row per feature and test in input order, including estimate, unscaled and moderated standard errors, signed statistic, nominal P, BH-adjusted P per test, natural-log odds B and the coefficient prior variance. `variance.tsv` gives means, residual and moderated variances and degrees of freedom. `joint.tsv` gives the joint test and a separate BH adjustment. Use `NA` in TREAT's B and effect-prior columns as unavailable. Do not interpret it as zero.

## Classify existing results

Prepare `p.tsv` with nominal P values and `effects.tsv` with signed coefficients. Both matrices must begin with `feature` and have matching unique row IDs and test columns. Use the same complete family for all tests.

```tsv
feature	A	B
g1	0.001	0.021
g2	0.008	0.2
g3	0.4	0.5
g4	0.6	0.9
```

```tsv
feature	A	B
g1	-0.5	1
g2	1	-0.1
g3	-0.2	1
g4	1	1
```

```sh
java -jar omicsmatic.jar limma-tools decide --p-values p.tsv --effects effects.tsv --family hierarchical --alpha 0.05 --out calls
```

This implements [decideTests.default](https://github.com/bioc/limma/blob/RELEASE_3_23/R/decidetests.R) with BH. The default `separate` adjusts within each column. `global` adjusts over the whole matrix. `hierarchical` computes Simes P per feature and screens by BH across features. For selected features it uses BH within the row and multiplies alpha by the selected fraction. Unselected rows get adjusted values of one. The example selects two features, giving a cutoff of 0.025. Calls for g1 are −1 and +1. Read the adjusted value with its cutoff in `decisions.tsv`. A call is significant at equality. An optional `--lfc` filter retains absolute effects at or above the cutoff after testing. To test an effect threshold directly use `fit --test treat`.

## Warnings and recovery

Check `analysis-status.json`, standard error and any `WARNINGS.md`. On **SKIP3**, restore the missing readable file. On **FAIL2**, check IDs, column order, numerical scale, rank, positive weights and test options. Use a new output directory. A failed or skipped analysis withholds all result tables. CLI syntax errors can occur before output creation. Dense matrix limits are one million rows and 50 million cells per input. Fit accepts up to 512 terms. Both commands limit the result size to ten million effects. Keep the full testing family when choosing software or memory capacity.

## Published evidence and independent checks

The [19 catalog entries and comparison results](limma-fit/RESULTS.json) distinguish the model checks from individual paper claims. The paired example reflects the comparison described in [P034](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/). [P023](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893915/) used limma-trend with covariates. The corresponding controls use simulated numbers. For the one-factor model with a common within-subject correlation, see [blocked fits](limma-block.md). Check more complex mixed models separately.

**Published comparisons.** [P195](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639096/) reports limma with voom 3.44. Its [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246125) supplies three complete result tables. The verifier matches all 31,432 unique gene IDs across tables before using their nominal P values and effects. With separate BH corrections, the largest absolute difference from 94,296 deposited adjusted P values was below 5 × 10⁻¹⁵. The alternative families are sensitivity checks. All three sets of signed decisions matched limma 3.68.5. These checks begin at the published statistics. They do not establish the original normalization, fitted effects or variance priors.

| Contrast | Separate calls at 0.05 | Global calls | Hierarchical calls |
| --- | ---: | ---: | ---: |
| G4 relative to G3 | 34 | 65 | 61 |
| SHH relative to G3 | 146 | 136 | 124 |
| SHH relative to G4 | 198 | 155 | 136 |

Using the same tests and alpha, global BH changed 84 calls relative to separate adjustment. Hierarchical decisions changed 111. The figures count individual switches in either direction.

**Check weighted contrasts directly when decisions depend on them.** In the synthetic weighted control below, the two contrast columns are group minus batch and their average. We refit with the design columns intercept, (group − batch)/2, group + batch and score, then compared the two direct coefficients with those contrasts. For 530 features, all 1,060 estimates agreed within 4 × 10⁻¹⁵. The largest absolute difference in adjusted P was 0.10074, changing 12 decisions at 0.05. Without weights the same check changed zero decisions. Both approaches are shown to illustrate the approximation. Whole-model F tests in the two parameterizations address different sets of terms.

**Independent refit.** The [P228 bulk data](https://zenodo.org/records/15391244) exercise the software on measured counts. We retained 36,923 rows with at least ten counts across 20 columns, then summed columns with a common sample prefix into seven samples. The design uses an intercept and condition. Both the prepared-weight run and the Java voom-to-fit run matched the R comparison with maximum scaled error below 4 × 10⁻¹³. Neither comparison selected a feature at BH ≤ 0.05. This is a software check on the deposited bulk data. [P228](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) describes a different pseudobulk analysis with batch effects. Do not interpret the test as a biological replication.

### Repeat the checks

Use an empty output directory. With permission, install limma 3.68.5 in R and provide Python 3.11 or newer. The comparison used R 4.6.1 and statmod 1.5.3. The artificial zero-variance case intentionally exercises a variance-offset warning. If installation is prohibited, skip the optional reference check. Use the original filenames for the [bulk archive](https://zenodo.org/records/15391244/files/bulkRNA-seq.zip?download=1) and the GEO tables for [G4 versus G3](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.G4.wrt.G3.tsv.gz), [SHH versus G3](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.SHH.wrt.G3.tsv.gz) and [SHH versus G4](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.SHH.wrt.G4.tsv.gz).

```sh
python tools/literature/limma_fit/verify.py --jar omicsmatic.jar --data downloads --out reference-checks
```

The [verifier](../../tools/literature/limma_fit/verify.py) checks all four file digests and runs the [R comparison](../../tools/literature/limma_fit/reference.R). It compares row identity, columns, missing and infinite values, variance estimates, df, coefficients, unscaled and moderated errors, statistics, probabilities, odds and decisions. Errors are absolute differences divided by the larger of one and the absolute reference. Tolerances are 10⁻⁷ for prepared fits, 10⁻⁶ for the full voom pipeline and 10⁻¹² for published BH values. In the JSON summary, `unchanged` denotes a zero decision, which does not establish equal expression.
 The [P228 bulk data](https://zenodo.org/records/15391244) exercise the software on measured counts. We retained 36,923 rows with at least ten counts across 20 columns, then summed columns with a common sample prefix into seven samples. The design uses an intercept and condition. Both the prepared-weight run and the Java voom-to-fit run matched the R comparison with maximum scaled error below 4 × 10⁻¹³. Neither comparison selected a feature at BH ≤ 0.05. This is a software check on the deposited bulk data. [P228](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) describes a different pseudobulk analysis with batch effects. Do not interpret the test as a biological replication.

### Repeat the checks

Use an empty output directory. With permission, install limma 3.68.5 in R and provide Python 3.11 or newer. The comparison used R 4.6.1 and statmod 1.5.3. The artificial zero-variance case intentionally exercises a variance-offset warning. If installation is prohibited, skip the optional reference check. Use the original filenames for the [bulk archive](https://zenodo.org/records/15391244/files/bulkRNA-seq.zip?download=1) and the GEO tables for [G4 versus G3](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.G4.wrt.G3.tsv.gz), [SHH versus G3](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.SHH.wrt.G3.tsv.gz) and [SHH versus G4](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246125/suppl/GSE246125_limma.SHH.wrt.G4.tsv.gz).

```sh
python tools/literature/limma_fit/verify.py --jar omicsmatic.jar --data downloads --out reference-checks
```

The [verifier](../../tools/literature/limma_fit/verify.py) checks all four file digests and runs the [R comparison](../../tools/literature/limma_fit/reference.R). It compares row identity, columns, missing and infinite values, variance estimates, df, coefficients, unscaled and moderated errors, statistics, probabilities, odds and decisions. Errors are absolute differences divided by the larger of one and the absolute reference. Tolerances are 10⁻⁷ for prepared fits, 10⁻⁶ for the full voom pipeline and 10⁻¹² for published BH values. In the JSON summary, `unchanged` denotes a zero decision, which does not establish equal expression.
