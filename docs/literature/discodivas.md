# DiscoDivas for precomputed scores

[P205](https://pubmed.ncbi.nlm.nih.gov/42235505/) combines polygenic scores fine-tuned in different cohorts using individual positions in a common principal component space. `discodivas combine` runs the interpolation in Java. It accepts existing scores and PCs. Training prediction models, projecting genotypes and estimating clinical risk are outside this operation.

**Use the default adjusted mode for the comparison with the authors' program.** In the [released R script](https://github.com/YunfengRuan/DiscoDivas/blob/ee8e5d996e6fc6ffaf04255e1cf0fa8ecce68524/DiscoDivas.R), turning off regression leaves a data.table in the combination loop. Its numeric column expressions returned column positions with data.table 1.18.6.1. All 80 synthetic individuals received the value 110 with four cohorts. The Java `--mode raw-formula` option explicitly computes the weighted sum of raw scores. It emits a warning and does not reproduce that constant output.

## Input and command

Use tab-separated files with unique text identifiers, headers and complete finite numeric values. The three tables must share the same score definitions, orientation and PC projection. Check the reference loadings, centering, scale, axis signs and allele orientation before running. An identical PC header alone cannot establish this.

| Option | Columns |
| --- | --- |
| `--medians` | `POP PC1 PC2 ... PCk` with at least two rows of fine-tuning cohort medians and at least five PCs. The [published example](https://github.com/YunfengRuan/DiscoDivas/blob/ee8e5d996e6fc6ffaf04255e1cf0fa8ecce68524/files/med.g1000.4pop.tsv) uses ten PCs. Supply the medians appropriate to your own scores. |
| `--pcs` | `IID PC1 PC2 ... PCk` with identical ordered PC columns. |
| `--scores` | `IID` followed by one column per POP, matched by name. Join prepared score files by individual ID before use. |
| `--shrinkage` | Optional list of nonnegative multipliers in median row order. Defaults to all ones. |

```text
java -jar JAR discodivas combine --medians medians.tsv --pcs individuals.tsv --scores input.tsv --shrinkage 1,0.9,1,1 --out combined
```

The example uses four cohorts. Choose a fresh output directory. Scores and coefficients retain the matched individuals in PC file order. Check `overlap.tsv` for excluded IDs. The released script exports coefficients for all PC rows. Java limits both output tables to the same matched rows and preserves text IDs, including leading zeroes.

## Calculation and diagnostics

For the Euclidean distance matrix D between cohort medians, compute d = D⁻¹1. For individual i and cohort j, multiply dⱼ by the supplied multiplier and divide by the distance from i to median j. Normalize by the signed sum across cohorts. Review `shrinkage.tsv` and `coefficients.tsv` for negative factors and extrapolation. These weights can be negative.

By default, fit each score separately against an intercept and all PCs within the matched sample by QR. Center residuals and divide by their sample standard deviation. The reported PRS in `scores.tsv` is the weighted sum of these scaled residuals. Its scale depends on which individuals were included. Use independent evaluation data for model assessment.

- **SKIP3** means a required file is missing. Restore the indicated input or skip this analysis.
- **FAIL2** indicates invalid input or an undefined calculation. Correct duplicate identifiers, incompatible columns, rank deficiency, vanishing residual variation, singular or ill-conditioned distances, an exact match to a median or a cancelling weight sum. Do not add arbitrary offsets to distances. A constant or rank-deficient PC design requires a different set of prepared inputs.
- **Exit 0** requires review of `WARNINGS.md`, especially ID loss, negative weights and unadjusted mode. Results are for research use.

## Independent comparison

For verification only, obtain the unmodified [R source and example medians](https://github.com/YunfengRuan/DiscoDivas/tree/ee8e5d996e6fc6ffaf04255e1cf0fa8ecce68524). Preserve the subdirectory `files` and original bytes. Install data.table, dplyr, stringr, rio, optparse and R.utils where permitted. Use Rscript and Python 3.11 or later.

```text
python docs/literature/discodivas/verify.py --source SOURCE --rscript RSCRIPT --java JAVA --jar JAR --out result.json
```

The verifier pins both files, runs the original program with and without adjustment and checks the raw formula separately against the original coefficients. On R 4.6.1, 320 coefficients and 80 adjusted scores agreed within 10⁻¹⁰ under a reversed individual order. It also rejects a zero distance and checks missing input. The public medians were used with synthetic individuals. No biobank or disease prediction performance was reproduced.
