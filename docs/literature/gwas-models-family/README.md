# Reproduce the synthetic comparisons

Use Python 3.12 or later with assertions enabled, Java 17 or later and a JAR from this source. For the two native commands use R with susieR 0.14.2, glmnet 5.2 and their dependencies. The reference scripts use the source files listed below. Check the SHA-256 before executing either source file.

| Argument | Download | SHA-256 |
|---|---|---|
| H2 | [h2gene.R](https://raw.githubusercontent.com/bogdanlab/h2gene/f70970f82f007196a9307ca2f81bc37f514b628d/R/h2gene.R) | `7f54daedb6eb7d168aab38d029d6c0dcbe21c31b09f706d55799ab6baa6745a1` |
| EPI | [training helper](https://raw.githubusercontent.com/fabiana1rossi/coTWAS/088fed14499626694aec303f6924164674c54a3a/STEP2.Training_cis/training_helper_functions_EpiXcan.R) | `2a97314983d668fda0e2379287856050ecc2b6cdcd34e220c147e6ccdf9b7b5f` |

From this directory use absolute paths for the two arguments above, the Java executable and the JAR. Start with new working directories.

```sh
mkdir her epi
(cd her && Rscript --vanilla ../check-h2gene.R "$H2")
(cd epi && Rscript --vanilla ../check-epixcan.R "$EPI")
python3 verify.py --jar "$JAR" --java "$JAVA" --her her --epi epi --report comparison-local.json
```

The first fixture simulates 600 individuals and 12 predictors, draws 500 posterior samples and compares five gene masks, including an empty mask. The second runs the study's penalty transformation and R glmnet on 80 synthetic samples, four fixed folds and ten prespecified lambdas. Both solvers use a tight tolerance. It compares raw factors, weights, loss and standard error, selected intercept, held-out and fitted values.

On Linux x86_64, with Java on PATH and the [pinned provider](../../gwas-models-family.md#sbayess), use a fresh directory.

```sh
python3 verify-sbayess.py --jar "$JAR" --gctb "$GCTB" --work check-s
```

The script simulates 1,100 individuals and 400 markers, builds full LD and compares an original SBayesS run with the CLI using the same seed. Seven parameter summaries and the unmodified marker and skeptical-SNP tables must agree. The short chain exercises integration, including the warning for nine flagged effects. Its parameter values have no study interpretation.

The recorded checks ran with R 4.6.1. R reported locale warnings and package builds for 4.6.2. Both reference scripts completed, and the comparisons passed the tolerances in [comparison.json](comparison.json).
