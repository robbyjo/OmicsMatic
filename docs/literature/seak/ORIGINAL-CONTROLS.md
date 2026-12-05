# Replaying the original SEAK controls

The quantitative and binary controls use the PLINK genotypes, covariates and outcomes distributed by the SEAK authors in version 0.4.3. Each has 50 simulated participants. The tests exercise the original release's independent-sample quantitative and binary models, the quantitative mixed model with a supplied background matrix, and its two quantitative conditioning approaches. Use the separate study comparisons for evidence from measured human cohorts. [Original source and fixtures](https://github.com/HealthML/seak/tree/2d49c3977b22ed26587c864967726ab3bb6ba70e) · [Pinned public reference and recovery](REFERENCE.json)

Run the standalone installer described in the workflow guide. The installer qualifies the original multi-eigenvalue Davies calculation after compiling its QFC extension. The recorded build used NumPy 1.21.6, SciPy 1.10.1 and statsmodels 0.13.5. The SEAK-only installation and the independently installed DeepRVAT environment produced byte-identical compiled QFC extensions on the test host. [Runtime fingerprints](CPU-RUNTIME.json) · [Installation and CLI](WORKFLOW.md)

## Score-test comparisons

Set `CHECKS` to the checkout's `tools/literature/seak`, `R` to a new private working directory, `PY` to the verified SEAK interpreter, and `JAR` and `JAR_SHA` to the executable and its verified SHA-256. Supply the packaged bridge source in the working directory for the checker to record its digest.

```sh
mkdir -p "$R"
cp src/main/resources/org/jlinalg/omics/seak/score.py "$R/score.py"
"$PY" "$CHECKS/prepare_controls.py" "$R/fixtures"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PY" "$CHECKS/original_controls.py" \
  "$R/fixtures" "$R/original-all.json"
"$PY" "$CHECKS/compare_controls.py" --work "$R" --target "$R/packaged-all" \
  --python "$PY" --jar "$JAR" --jar-sha256 "$JAR_SHA" \
  --receipt "$R/ORIGINAL-PACKAGED.json"
"$PY" "$CHECKS/edge_controls.py" --work "$R/edge-final" --python "$PY" \
  --jar "$JAR" --jar-sha256 "$JAR_SHA" --receipt "$R/EDGE-CONTROLS.json"
```

The original comparator calls `pv_alt_model` for both tail methods, obtains the score statistic and covariance eigenvalues from the release, and independently obtains quantitative one-column coefficients and variances where the API defines them. Its three sets contain one SNP, a pair, and three weighted SNPs. The supplied conditioning map exercises different numbers of common predictors by set, including an unconditioned set. The mixed-model background uses the released background genotypes. The edge checks cover an actual extreme-tail fallback, a single carrier, a completely zero score, and logistic separation affecting some or all tests.

## DeepRVAT input formats

The interoperability check restores the authors' randomly generated example from their source archive. Place the exact `deeprvat.zip` as `$R/deeprvat/author-example.zip`. Use the verified original DeepRVAT interpreter and model ZIP. This run scores the first 32 example individuals using the released annotations and source grouping, then independently tests both the original and Java score formats against SEAK's API. The six genes are chosen by score variation before association testing. The simulated Calcium outcome and age are from the example's phenotype table. [DeepRVAT software and data references](../deeprvat/REFERENCES.json)

```sh
"$DEEPRVAT_PY" "$CHECKS/deeprvat_interop.py" --work "$R/deeprvat" \
  --output "$R/interop-final" --models "$MODELS_ZIP" --python "$DEEPRVAT_PY" \
  --jar "$JAR" --jar-sha256 "$JAR_SHA" --receipt "$R/DEEPRVAT-INTEROP.json"
```
