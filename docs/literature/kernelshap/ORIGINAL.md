# Original R Kernel SHAP

`kernelshap explain-original` calls the original R function `kernelshap::kernelshap()`. It returns the contribution of each feature to a participant's prediction relative to the average prediction over the supplied background. Optional case weights enter both that baseline and the coalition predictions.

P191's notebook reports kernelshap 0.9.1, R 4.5.0 and glmnet 4.1-8. It predicts with `s="lambda.min", type="link"` for a binomial cv.glmnet fit, so each contribution changes the predicted log-odds. Selecting `type="response"` explains the predicted probability and changes the baseline. P191 sampled up to 500 evaluation and 250 background participants within its disease and ancestry design. Supply corresponding participant tables to reproduce that sampling choice. [P191 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13384252/) · [Study source assessment](PAPERS.md) · [Original documentation](https://cran.r-project.org/web/packages/kernelshap/refman/kernelshap.html)

## Explain a fitted model

```sh
java -jar omicsmatic.jar kernelshap explain-original \
  --model-rds my-fit.rds --predict-type link --lambda lambda.min \
  --data evaluation.tsv --background background.tsv --seed 47 \
  --r-library /path/to/kernelshap-lib --out explanations
```

Supply trusted RDS files created by you or another trusted source. R deserialization and the registered prediction method execute in the local R process. For cv.glmnet, the adapter aligns features to the fit and predicts from a numeric matrix. The defaults for this class are `lambda.min` and `link`. Standard R models such as `glm` receive `predict(model, newdata=...)` with an optional prediction type. Specify `--model-package NAME` to load another registered prediction method. Predictions must be finite numeric vectors or matrices with one row per sample and stable output columns.

To use exported coefficients, supply a TSV with first column `feature`, one remaining column per output, and one row per feature plus `(Intercept)`. For a binomial model, `--link identity` explains the exported linear predictor and `--link logit` applies the inverse-logit before explaining the probability. Export coefficients at your chosen lambda.

```sh
java -jar omicsmatic.jar kernelshap explain-original \
  --model coefficients.tsv --link identity --data evaluation.tsv \
  --background background.tsv --weights weights.tsv --method hybrid \
  --hybrid-degree 1 --m 100 --max-iter 100 --tol 0.005 --seed 47 --out weighted-fit
```

Data and background tables start with `sample` and have the same named numeric features. Columns may be reordered. The weights table starts with `sample<TAB>weight` and has one finite nonnegative value per background ID and positive total weight. Multi-output predictions retain separate baselines, SHAP values and SEs.

## Methods and outcomes

Auto selects exact enumeration through eight features. The package uses paired hybrid sampling for larger inputs. Its default enumeration degree is two for 4–16 features and one otherwise. Degree zero uses pure sampling. An explicit degree of `floor(p/2)` covers the entire kernel weight distribution. The original always pairs each sampled coalition with its complement and requires even `m`. Its default is `2p` samples per iteration for hybrid and `8p` for pure sampling. A single feature returns the exact prediction difference directly. A seed controls sampled coalitions; supply the same evaluation/background tables when repeating a comparison.

| File | Contents |
|---|---|
| `shap.tsv` | Sample, output, feature, SHAP contribution and source SE. Exact fits have `NA` sampling SE. |
| `predictions.tsv` | Prediction and background baseline per participant/output. Baseline plus the sum of feature contributions recovers the prediction to numerical precision. |
| `diagnostics.tsv` | Per-sample iterations and convergence. Exact fits use zero sampling iterations. |
| `settings.tsv` | Actual R and package version, model class, selected RDS lambda and prediction type, exact kernel-weight fraction, sampling batch size and dimensions. For portable coefficients, see the link option in manifest.yaml (default identity). |
| `original.log`, `analysis-status.json`, `WARNINGS.md` | Upstream diagnostics and user actions. |

**SKIP3.** Supply a working `--rscript` and the library containing kernelshap 0.9.1. Install the model's own R package for an RDS analysis. **FAIL2.** Review `original.log` for malformed input, unmatched IDs, model prediction errors or a singular sampled design. For a singular design, increase `--m`, or select exact enumeration when feasible. If iterations reach `--max-iter`, the estimates, source SEs and convergence flags remain available with a warning. Increase `--max-iter` or `--m` for a tighter estimate.

## Restore the private installation

```sh
python3 tools/literature/kernelshap/runtime_install.py --download \
  --rscript /path/to/Rscript --prefix /new/private/kernelshap-lib
```

The installer verifies ten unchanged CRAN archives, installs to a new library, checks versions in a fresh process and verifies a one-feature result analytically. For offline use, restore `kernelshap-sources.tar` and supply `--archive kernelshap-sources.tar` in place of `--download`. The exact source generations and checksums, including those for the model package and historical R interpreter, are recorded in the [reference manifest](ORIGINAL-REFERENCES.json).

On Linux, restore and unpack the R 4.5.0 archive to rebuild the study interpreter using the R development prerequisites.

```sh
cd R-4.5.0
./configure --prefix=/absolute/private/R450 --with-x=no --with-readline=no --enable-R-shlib
make -j6
make install
```

Select the resulting `R450/bin/Rscript` for the kernelshap installer. R 4.5.0 includes the recorded Matrix 1.7-3 and survival 3.8-3. Unpack `glmnet-model-sources.tar` and install the model dependencies in order. Rcpp 1.0.14 and shape 1.4.6.1 match the notebook. RcppEigen 0.3.4.0.2 was selected for compilation; its version was unreported.

```sh
export R_LIBS_USER=/absolute/private/kernelshap-lib
for src in Rcpp_1.0.14 RcppEigen_0.3.4.0.2 shape_1.4.6.1 glmnet_4.1-8; do
  /absolute/private/R450/bin/R CMD INSTALL --library="$R_LIBS_USER" "$src.tar.gz" || exit 1
done
```

The independent reference fits a five-fold binomial elastic net on the public `datasets::infert` case–control panel and calls kernelshap directly. The comparison uses the same model, weights, predictions, penalties and random seed. P191 participant data remain access-controlled. [Direct reference](../../../tools/literature/kernelshap/runtime_reference.R) · [Comparison harness](../../../tools/literature/kernelshap/runtime_qualify.py)

On both qualified R environments, all 11 model/method cases agreed with direct kernelshap. The largest absolute difference in a SHAP estimate was 9.99 × 10⁻¹⁶. Three deliberately iteration-limited rows retained their estimates and nonconvergence warnings. A singular paired sampling design preserved the original LAPACK error and exited with FAIL2. [Study-era numerical comparison](ORIGINAL-QUALIFICATION.json) · [Modern R comparison](ORIGINAL-MODERN.json) · [Verified package versions](ORIGINAL-INSTALLER.json)
