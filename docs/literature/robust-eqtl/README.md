# R015 validation of robust cis-eQTL estimates

[User guide](../../robust-eqtl.md) · [R015 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) · [Public source archive](https://zenodo.org/records/18936827) · [Pinned Git sources](https://github.com/fabiana1rossi/coTWAS/tree/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis)

## What the sources establish

The article identifies robustbase 0.99.4.1 and sfsmisc 1.1.20 for its cis-eQTL step. The [driver](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/2.cisEQTL.R) loads MASS. Its helper fits a dosage-only `rlm` model to normalized expression in each of four training sets, uses the ordinary coefficient summary for standard errors and [sfsmisc](https://cran.r-project.org/web/packages/sfsmisc/refman/sfsmisc.html) for the F statistic. That function requires an `rlm` object. The separate [robustbase](https://cran.r-project.org/web/packages/robustbase/refman/robustbase.html) run uses `lmrob` defaults and its coefficient t test. This comparison cannot establish which estimator produced the paper's results.

The two deposited scripts in [coTWAS_Source_Code.zip](https://zenodo.org/api/records/18936827/files/coTWAS_Source_Code.zip/content) matched the pinned Git files byte for byte. The release data ZIP directory had 42 entries including prediction models and association results. The names did not identify fold-level cis-eQTL estimates. No donor-level brain records were used.

| Source | SHA-256 |
| --- | --- |
| coTWAS_Source_Code.zip | `b5b289ed6a83aa6c87254901687b817cd5d5ae79fd2915b933916a511beb4d12` |
| STEP2.Training_cis/2.cisEQTL.R | `29f7374af31dc041ee5a4fd992299c22ace0d30379e8dee7a7a9977716aa1874` |
| STEP2.Training_cis/cisEQTL_helper_functions.R | `80bcdbdbcdcae3e28dec508cc1ea9c2a939d088e946cd4514290c929266f7c78` |
| [robustbase 0.99-4-1](https://cran.r-project.org/src/contrib/Archive/robustbase/robustbase_0.99-4-1.tar.gz) | `481edee7614f66a39d31d930e58ff02b1c4282e0daad51a106c6b7aa8011ff91` |
| [sfsmisc 1.1-20](https://cran.r-project.org/src/contrib/Archive/sfsmisc/sfsmisc_1.1-20.tar.gz) | `44630fa1821c01d57b03b4d7d4b1db32e04b83c5b931ee452b5e18cc59c3776b` |

## Numerical comparison

The control used Linux, R 4.6.2, MASS 7.3-65, sfsmisc 1.1-20, robustbase 0.99-4-1, DEoptimR 1.1-4 and matrixStats 1.5.0. The article reports R 4.5.0. A saved split assigns 192 synthetic observations to four equally sized folds. The panel contains two expression outliers, fractional dosages and variants at both edges of the cis window. Two variants fall outside the window, one has a missing value and one is constant in a training set. Twelve variants remain for 48 fits per engine.

- For each engine all 240 fold statistics (beta, SE, t, test statistic and P for 48 fits) agreed exactly with separate direct calls to the R packages.
- All 36 released summary values matched the unmodified `run_rlm_analysis` helper within 5.56 × 10⁻¹⁷ absolute error. No test variants were removed by the helper's subsequent pruning. With both estimators, separate checks of `meta_effect` gave the same error bound.
- For variant v1 the released pooled beta was 0.384124 with SE 0.0887065. The robustbase sensitivity estimate was 0.378695 with SE 0.107420.
- A wrong robustbase version (0.99-7) returned SKIP3. A zero-residual fit returned FAIL2. Neither run published results or fold statistics.

## Repeat the check

Use a new directory with [verify.R](verify.R) and the [original helper](https://raw.githubusercontent.com/fabiana1rossi/coTWAS/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/cisEQTL_helper_functions.R). Verify the helper checksum before sourcing it. Set `JAR` to an absolute path and install the stated dependencies into an authorized library. The check calls the saved-fold branch of the unmodified helper. It does not run the driver's package installer.

```sh
set -eu
echo '80bcdbdbcdcae3e28dec508cc1ea9c2a939d088e946cd4514290c929266f7c78  cisEQTL_helper_functions.R' | sha256sum -c -
Rscript --vanilla verify.R prepare
for engine in released robustbase
do
  java -jar "$JAR" robust-eqtl --engine "$engine" --input samples.tsv \
    --variants variants.tsv --region DLPFC --gene demo --chr 1 --tss 1200000 \
    --rscript "$(command -v Rscript)" --out "check-$engine" --no-config --no-log
done
Rscript --vanilla verify.R check
```
