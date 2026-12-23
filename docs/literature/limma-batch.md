# Remove batch effects from log expression in Java

For complete adjusted matrices, use `adjusted.tsv` with [sample PCA](deseq2-pca.md). Group labels control color only. Check which design terms you retained during adjustment.

For P046-style exploratory input, [regularize the log expression in Java](deseq2-rlog.md). Pass the resulting rlog.tsv directly to --matrix.

Use `limma-tools remove-batch` for an exploratory heatmap, sample distances or a PCA. It fits one model per feature and subtracts the estimated contribution of the unwanted terms. Java streams the matrix and optional weight rows together. No R installation is required to run the command.

**Keep the original measurements for inference.** Include batch in the statistical model when testing for differential expression. If donor and condition overlap, inspect `fit.tsv` before interpreting a plot. The [limma manual](https://bioconductor.org/packages/devel/bioc/manuals/limma/man/limma.pdf) describes the intended use of `removeBatchEffect`.

## Try the prepared example

From the repository root with the executable JAR, use a new output folder on each run. Both commands use the [same 12 samples](../../examples/limma-workflows/BATCH/matrix.tsv) with treatment retained.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar limma-tools remove-batch --matrix examples/limma-workflows/BATCH/matrix.tsv --design examples/limma-workflows/BATCH/design.tsv --batch examples/limma-workflows/BATCH/batch.tsv --out adjusted
java -jar build/cli/omicsmatic-0.4.1.jar limma-tools remove-batch --matrix examples/limma-workflows/BATCH/matrix.tsv --design examples/limma-workflows/BATCH/design.tsv --batch examples/limma-workflows/BATCH/batch.tsv --method robust --out robust
```

## Prepare the model

Use unquoted UTF-8 TSV files with unique IDs. Gzip is supported. Sample metadata must follow the matrix columns exactly. Keep leading zeros, internal spaces and literal identifiers such as `NA`. Only numeric expression and weights accept `NA` for missingness.

| Argument | Required columns and meaning |
| --- | --- |
| `--matrix` | `feature_id` or `feature`, then one column per sample. Use log-scale measurements. For [voom](voom-native.md) use `logcpm.tsv` with the matching `weights.tsv`. |
| `--batch`, `--batch2` | Separate metadata files with `sample_id` then `batch` or `batch2`. Each factor needs at least two observed levels. The two effects are additive. |
| `--covariates` | `sample_id` plus one or more finite numeric columns to remove, such as age and RIN. Include at least one nuisance input among batch, batch2 and covariates. |
| `--design` | `sample_id` plus finite numeric columns to keep. Include the intercept if wanted. The design is used literally. |
| `--group` | `sample_id` then `group` with at least two levels. Retain an intercept and group differences. Available in 3.68.5 only. Choose either group or design. Omitting both keeps just the intercept. |
| `--weights` | A precision matrix with matching feature and sample order, or `sample_id` then `weight`. Missing or nonpositive weights exclude an observation from the fit. The estimated correction is still applied at every finite expression value. |
| `--method` | `ls` (default) uses least squares. `robust` uses Huber IRLS after prior precision scaling, with MAD scale, tuning constant 1.345, relative residual tolerance 0.0001 and at most 20 updates. |
| `--edition` | `3.68.5` (default) subtracts each numeric covariate's unweighted mean over all samples before omitting observations. `3.46.0` uses raw covariates. This switch selects the adjustment convention only. |

The metadata ID header may also be `sample`. Factor levels are strings in Java natural order. Match R's factor order when checking results, especially for confounded models. The first group is the reference. Each batch has one column per level except the last, which gets −1 in every column. Ordered QR keeps the retained columns first and tests each remaining column at a relative tolerance of 10⁻⁷. See [the original workflow](LIMMA_WORKFLOWS.md) for fitting in R.

## Read the result and act on warnings

- `adjusted.tsv` preserves the original feature and sample order. Missing expression stays missing. `coefficients.tsv` lists retained terms, both batch terms, then covariates. `model.tsv` and `levels.tsv` show the exact design and coding.
- `fit.tsv` gives usable observations, fitted rank, iteration count, status and unestimated terms. A `rank_deficient` fit reports `NA` for aliases. Only subtraction treats these as zero. Check the design for confounding. A `no_fit` row remains unchanged with rank zero. Robust fits require more usable observations than columns. For `iteration_limit`, inspect the last estimates and potential outliers before use.
- Review console warnings and `WARNINGS.md`. Exit 3 (`SKIP3`) means a required input is unavailable. Supply it and retry. Exit 2 (`FAIL2`) indicates invalid input, a singular robust fit or an output conflict. Fix the reported problem and choose a fresh directory. Failed runs never publish partial numerical tables.

## Links to the catalog

| Paper | Reported use and validation scope |
| --- | --- |
| [P046, Nature](https://doi.org/10.1038/s41586-026-10987-6) | The authors adjusted regularized-log data for individual differences before clustering. We matched all 14 public [4DN libraries](https://data.4dnucleome.org/browse/?type=ExperimentSetReplicate&dataset_label=RNA-seq+on+fetal+cortical+glial+cells) to [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip), sheet Tab1_2. The paired checks retain cell type and remove donor. The exact transformation and design used by the authors are unspecified. |
| [P168, Nature Genetics](https://doi.org/10.1038/s41588-026-02697-6) | Proteograph plate adjustment followed PepCal and MaxLFQ processing. Controlled [protein and plate data](https://www.genesandhealth.org/researchers/apply-for-access/) are unavailable here. Use the plate factor on prepared log protein measurements. |
| [P201, AJHG](https://doi.org/10.1016/j.ajhg.2024.09.004) | The study accounted for RIN, sequencing batch, age and blood cell proportions. The [study script audit](dexseq/PAPERS.md) records robust correction on log₂(abundance + 1). The native operation stops at adjusted log values. The original Salmon inputs, retained design and downstream isoform calculations remain outside this comparison. |

**P046 has two distinct sets of donors.** Four donors contributed paired oRG and vRG samples. Three others contributed paired MG and OPC samples. The separate fits have full rank. Combining them gives rank 9 for 10 columns. A pooled correction cannot uniquely separate every donor and cell-type effect. Use the separate fits for within-pair comparisons.

**The P046 control uses rounded gene counts without length offsets.** All 833,364 expected counts matched the independent import. Of 100,614 zero effective lengths, 595 had positive counts. We retained all 59,526 genes, rounded 30,431 fractional counts, used a one-group design and ran blind DESeq2 rlog on all 14 libraries before subsetting. The 28,970 all-zero genes after rounding stayed in the comparison. These choices test the adjustment method. They do not establish the authors' settings or reproduce their clustering.

## Repeat the independent check

[Input pins](limma-batch/REFERENCES.json) list source URLs, sizes, checksums, article paragraph locations and the roster. The [comparison results](limma-batch/RESULTS.json) give the largest absolute discrepancies and diagnostic counts. The [checker](../../tools/literature/limma_batch/check.py) expects Python 3.11+, R 4.6.1, limma 3.68.5, MASS 7.3-65, tximport 1.40.0 and DESeq2 1.52.0. The historical test loads only the verified 3.46.0 removal function and uses 3.68.5 for fitting. If the reference environment is unavailable, skip the reference check until it can be supplied.

Place the 14 original TSVs in `inputs/rna/` and the original `airway_1.32.0.tar.gz` and `limma_3.46.0.tar.gz` archives in `inputs/`. Keep the verification directory separate from production results.

```sh
python tools/literature/limma_batch/check.py --jar build/cli/omicsmatic-0.4.1.jar --dataset inputs --out batch-check
```

The checker compares adjusted expression, coefficients, missingness, model columns and row ranks. It also exercises 63,677 genes from the [airway dataset](https://bioconductor.org/packages/airway/) with voom precision weights, the prepared example, both covariate conventions and controlled robustness cases. P168 and P201 are method checks only.
