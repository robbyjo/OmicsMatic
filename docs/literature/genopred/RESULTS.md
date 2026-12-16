# GenoPred comparison for R039

The [verifier](verify.py) checks the SHA-256 digests of two files from [GenoPred revision 278467b](https://github.com/opain/GenoPred/tree/278467b944dc9a119d574c8b730cb76e8775627f), evaluates their R scaling, model training, prediction and keep-file expressions, and generates anonymous synthetic score matrices. The [MCS filter](../../genopred.md) is checked separately in Python using those upstream scores and probabilities.

On 270 reference and 155 target rows, all **930 scaled components**, **775 rounded probabilities** and **77 retained assignments** agreed. The default filter left 78 rows unassigned. Training selected alpha 1 and lambda 0.00595686081323319 with seed 7121. The separate MCS profile excluded five rows per input flag or missingness criterion, 113 outside the selected group and one PC1 outlier. The remaining 26 passed. A missing R executable returned 3 and an invalid cutoff returned 2. Neither failure published assignments.

The pilot used JDK 21 with Java 17 bytecode, R 4.6.1, caret 7.1.0, glmnet 5.2 and data.table 1.18.6.1. Five JUnit tests passed. R reported that several packages were built for R 4.6.2. Record package versions and review fit warnings before interpreting a new run. This validates the statistical steps on synthetic PCs. It does not reproduce restricted MCS data, genotype preprocessing, or a whole paper.

Run with Python 3.10 or newer, Rscript, the R packages above and a fresh working directory. Pass an absolute JAR location and a new receipt file. The source files can also be supplied via `--source-cache DIR` with the original filenames and bytes.

```sh
python docs/literature/genopred/verify.py --jar /path/to/omicsmatic.jar \
  --work /path/to/new-check --receipt /path/to/new-summary.json
```
