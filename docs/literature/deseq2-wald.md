# Test and rank fitted DESeq2 coefficients in Java

Use `deseq2-tools wald` to test one unshrunken log2 fold change per feature. One file represents **one complete testing family** for one coefficient or contrast. The Java command needs no R installation. For raw counts and matrix-based Wald or likelihood-ratio tests, use the [count fitting guide](deseq2-fit.md). For formula designs, arbitrary contrasts or shrinkage, follow the [original DESeq2 examples](../../examples/deseq2-inference/README.md).

**Check the fit before using the results.** Keep the original direction of the contrast. Include nonsignificant genes, excluded rows and the original precision. A table of hits alone changes the multiple-testing correction. A missing raw P value and a missing adjusted P value have different meanings.

## Example

This example uses a two-sided test against zero. It selects genes with BH-adjusted P below 0.05 and absolute log2 fold change above 1. The effect-size cutoff affects only the selection. Use a fresh output directory.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar deseq2-tools wald --input controls/normal.tsv --filtering false --alpha 0.05 --min-abs-lfc 1 --out example --no-config --no-log
```

Generate `controls/normal.tsv` with the first command under [Verification](#verification), or substitute your fitted table. Both tested packages selected 17 of 240 example rows. Four rows had no testable P value.

To test evidence that the true absolute log2 fold change **exceeds 1**, use `--lfc-threshold 1 --alternative greaterAbs` in place of `--min-abs-lfc 1`. This changes the P values.

## Input and exclusions

Use a UTF-8 TSV with these exact columns in order. For comma-separated files add `--format csv`. A blank first CSV header is accepted for row names.

```text
gene	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
```

- Supply unique, nonblank feature IDs, finite nonnegative normalized means and positive standard errors for estimable rows. Use `NA` for missing numbers. Preserve `NaN` where present.
- For seven columns, supply unthresholded two-sided Wald results. The command checks the statistic and finite P values against the estimates. It keeps the validated originals for the default test. Use `--recompute true` to recalculate them. Changed hypotheses always recalculate the test. Source exclusions stay excluded. The adjusted column is always recalculated.
- With only the first four columns, the command tests all complete fits. It cannot infer exclusions such as Cook's outliers. Return to the seven-column table if those exclusions matter.
- The default uses normal tails. Append `tDegreesFreedom` to either schema for t tails. Use positive degrees of freedom for each testable row.
- The limit is 970,873 rows with independent filtering and 1,000,000 without. For larger families use the original R workflow. Never split a family to fit a limit.

## Test and selection

The reference is [DESeq2 1.52.0 results.R](https://github.com/thelovelab/DESeq2/blob/RELEASE_3_23/R/results.R). Let T denote the nonnegative `--lfc-threshold`, default 0.

| Alternative | Evidence sought |
| --- | --- |
| `greaterAbs` (default) | Absolute effect exceeds T, using the sum of both tails |
| `greaterAbs2014` | Absolute effect exceeds T, using the legacy doubled tail |
| `greaterAbsUPSHOT` | Absolute effect exceeds T under a unimodal null centered on zero, normal only |
| `lessAbs` | Absolute effect below T, requiring T > 0 |
| `greater` | Effect above T |
| `less` | Effect below −T |

The default `--filtering true` uses base means and the DESeq2 1.52.0 independent filter at `--alpha 0.1`. Inspect the 50 candidate thresholds in `filter.tsv`. With `--filtering false`, BH uses all finite raw P values. Choose the alpha intended for reporting. It also affects the adaptive filter. See the [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

Read `results.tsv` and `audit.tsv` together. A finite raw P value can have a missing adjusted P value after filtering. Inspect `selected.tsv` for strict comparisons against alpha and the optional absolute effect cutoff. Use `--inclusive true` to include equality in both comparisons. **`--screen pvalue` selects on raw P and provides no FDR control.** The default screen uses `padj`.

For the default zero-threshold test, `wald-ranks.tsv` orders finite statistics with finite raw P values from highest to lowest. Ties retain input order. Genes with only a missing adjusted P value remain eligible. This implements the signed Wald ranking used as a step in [P133](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695660/). [P163](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525197/) uses a different signed score based on adjusted P. Confirm the intended score before enrichment.

**On warning or failure**, read `WARNINGS.md` and `analysis-status.json`. For missing input (SKIP3), restore the complete table. For invalid rows (FAIL2), check the reported row, precision, duplicate IDs, fit type and distribution. Rerun in a new directory. Neither case should expose result tables.

## Verification

From the repository root use Java 21, Python 3.11 or newer and a UTF-8 R session with DESeq2 1.52.0. Choose new output paths. R and Python are needed only to repeat the reference checks. If the R installation is unavailable and installation is prohibited, skip the R comparison and record that limitation.

```sh
Rscript --vanilla tools/literature/deseq2_wald/reference.R controls
python tools/literature/deseq2_wald/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --controls controls --report reference.json
python tools/literature/deseq2_wald/check_p228.py --java java --jar build/cli/omicsmatic-0.4.1.jar --archive bulkRNA-seq.zip --report study.json
```

The last command uses the unmodified [P228 bulk RNA archive](https://doi.org/10.5281/zenodo.15391244). It checks the archive size and SHA-256, recomputes two-sided results from the deposited estimates and compares all rows, exclusions, adjustment and selection at adjusted P < 0.1. Independent BH checks use the entire finite family per table, including 46 ERCC rows in the neuron table.

| Table | Rows | Missing raw P | Selected |
| --- | ---: | ---: | ---: |
| iPSC | 19,102 | 239 | 123 |
| NPC | 19,093 | 0 | 1,393 |
| Neuron | 20,015 | 0 | 947 |

These tables support a check of two-sided results. The separate one-sided downregulation analysis in [P228](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) remains outside that comparison. The [recorded results](deseq2-wald/RESULTS.json) also cover 80 R comparisons across 32,160 synthetic result rows, including normal and t tails, changes in alpha and filtering, and two invalid or missing input checks.

The catalog records 44 DESeq2 uses across 42 papers. Examples of related methods include [P020](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/), [P031](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872457/), pseudobulk testing in [P096](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631765/) and pairwise comparisons in [P098](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649585/). These links document the use cases. The checks above establish neither exact historical versions across those studies nor reproduction of their complete analyses.
