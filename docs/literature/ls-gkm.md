# LS-GKM score evaluation and precomputed C-SVC

[P046](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/) reports held-out discrimination in four groups. The native Java command evaluates supplied scores. A separate numerical check fits binary C-SVC on a small, anonymous matrix supplied by the caller. It does not generate a sequence kernel, reproduce the original training, or run the upstream programs.

## Evaluate held-out scores

```text
java -jar omicsmatic.jar ls-gkm evaluate --input scores.tsv --out evaluation
```

Use a tab-separated header with `group`, `id`, `label` and `score`. IDs must be unique within each group. Both classes must be present. Use +1 (or 1) for positives and -1 for negatives. Larger finite scores favor positives.

* `curve.tsv` has one row per distinct threshold, descending within each group. Counts include the threshold. Equal scores enter as a single block. The origin is implicit.
* `performance.tsv` counts tied blocks, including same-class ties. ROC AUC gives half credit to tied positive-negative pairs. The PR integral interpolates both counts linearly through each block and integrates precision over recall as in [PRROC 1.4](https://github.com/cran/PRROC/blob/cf6b4b4324e50e35b0735852b2690a6715d24070/R/PRROC.R). Average precision instead weights the precision at the end of each block by its recall increment.

[Supplementary Table 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip), worksheet Tab8_5, contains 48,131 scores. The verifier checks every threshold against independent cumulative counts and each ROC area using ranks. The [authors’ evaluation](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig4/Model_Test/MG/AUC_Test.R) places positives first. The last column comes from [Extended Data Fig. 7d](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/5fdf/13668669/7c87d5f0c4a7/41586_2026_10987_Fig12_ESM.webp). The precision–recall quantities are additional calculations.

| Group | Positives | Negatives | Thresholds | ROC AUC | Figure |
| --- | ---: | ---: | ---: | ---: | ---: |
| vRG | 6,675 | 5,867 | 12,457 | 0.934972 | 0.935 |
| oRG | 6,590 | 5,906 | 11,136 | 0.974739 | 0.975 |
| OPC | 6,141 | 5,772 | 11,852 | 0.956555 | 0.957 |
| MG | 5,729 | 5,451 | 11,103 | 0.961214 | 0.961 |

## Check an existing numerical similarity matrix

```text
java -jar omicsmatic.jar ls-gkm fit --input similarities.tsv --out fitting --refit true
```

Use the leading columns `id`, `label`, `partition`, followed by a column per ID in matrix order. Provide each row once. Each of `train` and `test` must include both labels. Values must be finite in [-1,1], exactly symmetric, with unit diagonal. A Cholesky check adds 1e-10 to the diagonal for that check alone. Dense validation uses quadratic storage and cubic time. The command accepts 4 to 2,048 cases.

**Check matrix provenance before interpreting results.** The paper describes type 4. [Upstream v0.1.2](https://github.com/Dongwon-Lee/lsgkm/blob/d7ef90f7cb326b190619c51a13843da48c99e239/src/gkmtrain.c#L151-L168) defaults to type 2. The study release and its exact training matrix remain unknown. The installed Java LIBSVM version is recorded in the manifest. Upstream integrates LIBSVM 3.18.

Training uses positives first, preserving matrix order within each class, C = 1, tolerance 0.001, no shrinking, weights or probability calibration. `models.tsv` and `support.tsv` give the signed coefficients and intercept (negative rho). `scores.tsv` reports held-out decisions in full precision and rounded to six significant digits as in the upstream text format. Both score series have their own curve and performance rows. Optional refitting on all rows happens after evaluation and adds only model and support rows. The default is false.

**SKIP3** means an input is unavailable. Restore the named file. **FAIL2** means the invocation or data need correction. Check stderr and any `WARNINGS.md`, correct the condition and retry with a new output directory. Skipped and failed analyses publish no numerical tables.

## Repeat the checks

Use Python 3.11+ with openpyxl, NumPy and scikit-learn, Rscript and Java 17+. Place the files listed in [verify.py](ls-gkm/verify.py) under their listed names in one directory. Extract Table8.xlsx from the linked ZIP. The verifier checks each SHA-256 before use and runs offline. The [workbook audit](ls-gkm/study.py) reads only numerical score columns. No study input is needed for routine command use.

```text
python -I -B docs/literature/ls-gkm/verify.py --source DIRECTORY --rscript RSCRIPT --java JAVA --jar JAR --out NEW.json
```

Nine synthetic score groups check ROC and PR areas against PRROC and average precision against scikit-learn. Three synthetic matrices check training and refit supports, coefficients, offsets and held-out scores against scikit-learn's precomputed-kernel SVC. Both solvers belong to the LIBSVM family. These checks cover the numerical steps only.
