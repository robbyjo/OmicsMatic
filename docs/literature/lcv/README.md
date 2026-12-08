# LCV for a pair of GWAS traits

LCV estimates the genetic causality proportion (GCP) from genome-wide signed summary statistics. Under its single latent-variable model, a positive GCP favors the direction from the first trait toward the second. The sign of the genetic correlation describes a separate property. For instance, reversing the effect scale of one trait reverses the estimated correlation while preserving the GCP direction. Use the posterior SD, the test of zero GCP and the heritability diagnostics together. [Method and assumptions](https://doi.org/10.1038/s41588-018-0255-0) · [Original implementation](https://github.com/lukejoconnor/LCV/tree/39950a8b9c67d812a5f7ec8a1df6951942cb258e)

## Prepare the data

Use signed Z statistics for the effect allele `A1` in each study. The two studies and the LD reference should have similar ancestry and use compatible identifiers and genome builds. The authors recommend common SNPs with allele frequency above 5% and exclusion of the MHC. Apply the frequency and study-specific quality filters when preparing the GWAS inputs. Supply the MHC coordinates appropriate to the study if that interval has not already been excluded. [Authors’ input guidance](https://github.com/lukejoconnor/LCV/tree/39950a8b9c67d812a5f7ec8a1df6951942cb258e#details-and-potential-issues)

```shell
java -jar omicsmatic.jar lcv harmonize \
  --trait1 lipid.tsv.gz --trait2 coronary.tsv.gz --ld eur-ld.tsv.gz \
  --exclude-region 6:25000000-34000000 --out harmonized
java -jar omicsmatic.jar lcv fit --input harmonized/aligned.tsv --out lcv-result
```

The example uses an inclusive MHC exclusion in GRCh37. Plain and gzip-compressed TSVs accept standard double-quoted fields from R, including quoted headers and doubled quotes inside identifiers. Supply GWAS files with `SNP A1 A2 Z` and an LD table with `CHR BP SNP L2`. When GWAS chromosome or position fields are present, the harmonizer checks them against the reference. It sorts retained variants by chromosome and position and aligns trait 2 to the effect allele of trait 1. It records a decision for every reference SNP and the counts of input rows outside the reference. The default excludes strand-ambiguous A/T and C/G pairs. Use `--palindromic same-strand` only when both studies document a common strand. `fit` also accepts a prepared file with `CHR BP SNP L2 Z1 Z2` and optional `WEIGHT`.

## Fit and interpret

The default estimates both trait intercepts and the cross-trait sampling intercept. It weights variants by 1/max(1, LD score) and partitions the ordered SNPs into 100 contiguous groups. Each delete-one fit recomputes the intercepts, genetic correlation and mixed fourth moments. The final block contains the remainder when the variant count is not divisible by the block count. The posterior uses a uniform prior over 201 GCP values from −1 to 1. For an existing study, reproduce its SNP mask, weights, scale and intercept choices before comparing estimates. [Original algorithms and input interface](https://github.com/lukejoconnor/LCV/tree/39950a8b9c67d812a5f7ec8a1df6951942cb258e/R)

- **`result.tsv`** gives the signed test statistic, two-sided P for GCP = 0, posterior mean GCP, posterior SD, genetic correlation and its jackknife SE. It also reports separate directional tests of full genetic causality at +1 and −1, and heritability Z statistics for each trait.
- **`jackknife.tsv`** gives the first and last omitted data rows (one-based, inclusive), two mixed cumulants, genetic correlation, trait scales and all three sampling intercepts for each block.
- **`posterior.tsv`** gives the signed statistic, likelihood and normalized posterior mass at each grid point. `--sig-threshold X` limits high-signal SNPs during intercept estimation in each deletion. Those SNPs still enter the subsequent regressions and moment estimates.
- **Fixed intercepts** require the units used by the caller. For Z statistics, a fixed marginal null variance of 1 corresponds to `--trait-intercept fixed --n1 1 --n2 1`. For signed effects on normalized genotypes, use the corresponding sampling variance 1/N. To fix the cross-trait sampling covariance, pass `--cross-intercept fixed --overlap-intercept X`. Account for overlapping samples when choosing X.

## Genome-wide numerical checks

The native and original implementations were compared on 990,725 aligned UK Biobank height and BMI variants across all 22 autosomes. The default fit gave GCP 0.608 (posterior SD 0.247), genetic correlation −0.211 (SE 0.0329) and a two-sided P of 0.0191 for zero GCP. Swapping the traits gave GCP −0.608. Negating the BMI effects reversed the genetic correlation and preserved GCP. These results describe this specific pair of phenotype definitions and samples.

All 60 summary fields across six settings agreed within 1.30 × 10⁻¹² after scaling each difference by max(1, |original|). The maximum absolute difference in log₁₀ P was 1.76 × 10⁻¹¹. After correcting quoted-field intake, the six result tables and twelve jackknife/posterior tables were byte-identical to the initial unquoted benchmark. Independent calls to the original moment estimator also checked every delete-one block and all 201 posterior grid values for the default fit. [Numerical comparison](NATIVE-COMPARISON.json) · [Archive recovery](NATIVE-RETENTION.json) · [Packaged validation](BUILD.json)

## Warnings and required action

**Weak heritability or correlation.** A heritability Z below 4 produces a very-noisy warning and a value from 4 to below 7 produces a borderline warning. Check both GWAS and the LD panel before interpreting the direction. When |rho/SE| is below 2, uncertainty in genetic correlation can make the GCP test conservative. Warnings appear on the console and in `WARNINGS.md`.

**Invalid data or undefined fit (exit 2).** For unsorted rows, prepare a position-sorted, allele-aligned input. For duplicate IDs, resolve the source record identity. For singular regression, negative variance or undefined posterior, check ancestry, LD variation, signed effect scale, intercept choice and low-heritability traits. The diagnostic identifies the affected fit or input. Retry in a new output directory.

**Missing prerequisite (exit 3).** Restore the indicated input or, for `lcv original`, supply an R executable and the pinned, separately installed upstream sources. Native commands use the project JAR.

[Cataloged study](PAPERS.md) · [Independent published comparisons](REVIEW.md) · [Original R setup and comparisons](ORIGINAL.md)
