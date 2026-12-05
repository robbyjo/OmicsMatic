# SEAK score tests in Java

Use `seak test-native` for quantitative or binary phenotypes with fixed-effect covariates. A linear kernel tests a set of feature columns jointly. A burden test sums the supplied signed, weighted columns before testing. For one gene impairment score per gene, omit `--sets` to test each column on its own. The native calculation runs offline with Java. [Original SEAK 0.4.3 methods](https://seak.readthedocs.io/en/latest/reference/seak.html#module-seak.scoretest)

```sh
java -jar omicsmatic.jar seak test-native \
  --samples samples.tsv --phenotype phenotype --covariates age,sex \
  --scores scores.tsv --sets sets.tsv --trait quantitative --kernel linear \
  --condition doses.tsv --condition-sets gene-condition.tsv \
  --condition-mode covariate --method auto --out associations
```

The first two input tables identify each row by `sample_id`. The set map specifies `set_id`, `feature_id` and an optional signed `weight`. The conditioning map associates set IDs with dosage columns. With `--condition-mode covariate`, selected dosage columns enter the null model as fixed effects. For quantitative phenotypes, `--condition-mode g2` instead applies SEAK’s conditional score formula to the supplied columns. It uses the original residual variance and the Schur complement of the conditioning columns’ covariance. For binary phenotypes, use covariate conditioning. For a kinship model, use the original runtime through `seak test`. [Original source](https://github.com/HealthML/seak/blob/2d49c3977b22ed26587c864967726ab3bb6ba70e/src/seak/scoretest.py)

The quantitative null estimates residual variance with the number of supplied design columns in the denominator adjustment. A constant nonzero covariate counts as an intercept. The binary null fits logistic regression and weights both the design and features by the fitted standard deviations. Native testing preserves SEAK’s unstandardized score and uses its covariance eigenvalues to calculate the null probability. A single quantitative predictor additionally yields a regression coefficient and its estimated variance when eligible. Binary logistic separation, singular fits and nonconverged native null models are reported as unreportable. Check the phenotype, covariates, case counts and original fit diagnostics before interpreting results.

| Probability method | Behavior |
| --- | --- |
| `davies` | A zero statistic returns 1. A single covariance eigenvalue uses the exact scaled chi-square tail. For multiple eigenvalues, Java evaluates Davies’ AS 155 with the release’s one-million-term budget and absolute accuracy target of 1e-7. An integration failure or exact zero tail triggers the original saddle fallback. |
| `saddle` | Uses the release’s Kuonen approximation. A standardized root within 1e-4 of zero gives NaN. The output identifies this as unreportable. |
| `auto` | Starts with the SEAK Davies path and adds the DeepRVAT caller’s retry with saddle when a negative p-value remains. |

Read `results/tests.tsv` for each test’s statistic, method used, probability, status, and diagnostic message. In particular, inspect any singular conditioning matrix or undefined coefficient. The original uses a pseudoinverse when direct inversion of the G2 covariance fails. If possible, remove redundant conditioning columns and compare the results. A singular or poorly supported model can still generate a finite probability. [Numerical comparison](NATIVE-COMPARISON.json) · [Original probability implementation](https://github.com/HealthML/seak/blob/2d49c3977b22ed26587c864967726ab3bb6ba70e/src/seak/cppextension/QFC.cpp)

## Reproduce the native comparisons

Use the published v0.4.3 archive and its two included 50-sample PLINK fixtures. In the pinned original SEAK environment, run `prepare_controls.py` to create the aligned TSV inputs and `original_controls.py` to calculate independent original scores, covariance spectra, probabilities and eligible coefficients. Then run the following from the project root on Linux with Java 21. The qualification script writes the aggregate numerical agreement and its original model cases. [Pinned archive and restore command](REFERENCE.json) · [Licensed AS 155 notice](../../../src/main/resources/META-INF/licenses/SEAK-Davies.txt)

```sh
python tools/literature/seak/native_compare.py \
  --jar /path/to/omicsmatic.jar --fixtures /path/to/fixtures \
  --oracle /path/to/original-all.json --work /new/native-comparisons \
  --probe tools/literature/seak/SeakSpectrumProbe.java --out /path/to/native-comparison.json
```

The authors’ packaged PLINK files provide software test inputs. P154 used UK Biobank exomes. Its supplementary association tables and separate public observational checks are described in the study report. [Study results and limits](STUDIES.md)
