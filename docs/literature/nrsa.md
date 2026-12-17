# Human gene-body count comparisons with NRSA figure rules

The [P163 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525197/) credit NRSA with measuring changes in gene bodies. Figure 5 reports two biological replicates and an adjusted P cutoff of **< 0.05**. Extended Data Figure 7f uses **< 0.10** to summarize the first detected change at 1, 4 or 12 hours. The command implements these two statistical tasks on already selected, anonymous human measurements.

**Scope and assumptions.** Supply raw integer counts for a preselected set of gene bodies. Upstream counting, eligibility, transcript selection, biological design and linkage to other measurements remain the caller's responsibility. The study did not specify its NRSA release or full DESeq2 settings. Both [legacy archives](https://cqsweb.app.vumc.org/NRSA/) returned HTTP 404 during review. This implementation follows the [published NRSA method](https://doi.org/10.1186/s12864-018-5016-z) and the [authors' guide](https://cqsweb.app.vumc.org/NRSA/). It uses the project's guarded R DESeq2 worker. The [successor's statistical code](https://github.com/chc-code/eNRSA/blob/be31bbac43bc141aa860e449143ff2f8ebc94d5e/utils.py#L1459-L1515) uses a different engine, PyDESeq2, and describes numerical differences. Only the reciprocal factor convention follows that [source detail](https://github.com/chc-code/eNRSA/blob/be31bbac43bc141aa860e449143ff2f8ebc94d5e/utils.py#L1686-L1691). Historical wrapper execution and exact study results remain unverified.

## Compare one time point

Use a new output directory each time. Paths below are examples. All inputs are unquoted UTF-8 TSV. Keep paths, sample names and gene IDs anonymous. Captures retain supplied tables, paths and runtime logs.

```text
java -jar omicsmatic.jar nrsa compare --input counts.tsv --samples groups.tsv --rscript /private/bin/Rscript --r-libraries /private/R-lib --out hour1
```

* `counts.tsv` starts with `gene` and the sample IDs in group table order. Each row has one unique anonymous gene ID followed by nonnegative integer counts. Use the full eligible set to estimate normalization and dispersions. A handful of rows may be insufficient to fit a trend.
* `groups.tsv` has exactly `sample` and `condition`. Use each sample once. Both `control` and `test` require at least two independent biological replicates. Effects are log2 test over control. For paired or adjusted designs, use the full DESeq2 interface with an explicit model.
* `--rscript` points to R 4.6.1. `--r-libraries` lists private directories containing DESeq2 1.52.0, jsonlite and dependencies. Use the platform path separator between libraries. Where installation is permitted, the project provides `Rscript --vanilla tools/literature/install_deseq2_runtime.R NEW_LIBRARY NEW_REPORT allow`. The analysis itself performs no installation.
* Default normalization uses DESeq2's median of ratios on eligible rows. This assumes most counts are stable or changes are balanced. `--size-factors sf.tsv` instead supplies positive **divisors**, with columns `sample` and `size_factor` in sample order. If supplied values are normalization multipliers, take their reciprocals first. Never rescale input counts before fitting.

The model uses an intercept and condition, a negative binomial Wald test, a requested parametric dispersion trend, standard DESeq2 outlier handling and Benjamini–Hochberg adjustment. Independent filtering uses alpha 0.10 once. Both captions are evaluated strictly on the same adjusted P values. That choice preserves nested calls and may differ from separate filtering at each alpha. No fold-change threshold or shrinkage is imposed. Review `inference/worker/worker-report.json` for any fit fallback.

| Output | Interpretation |
| --- | --- |
| `gb_change.tsv` | Input row order, normalized mean, log2 fold change, standard error, Wald statistic, raw P, adjusted P and separate `figure5` and `extended7` decisions. Each decision is `increase`, `decrease`, `no` or `NA`. |
| `nf.tsv` | Sample, size factor and reciprocal normalization multiplier. |
| `inference/` | DESeq2 capture including normalized counts, model settings, package checks and worker logs. Use `inference/verify-request.json` for the adapter's structural check. |

## Summarize the first detected change

```text
java -jar omicsmatic.jar nrsa first-change --hour1 hour1/gb_change.tsv --hour4 hour4/gb_change.tsv --hour12 hour12/gb_change.tsv --out timing
```

This Java operation also works without R on prepared result tables containing `gene`, `log2FoldChange` and `padj`. Use identical sets of unique anonymous IDs, a common control definition and the same effect orientation across hours. Row order may vary. A missing value is `NA`. A numeric adjusted P requires a finite effect and a significant call requires a nonzero direction.

* `first_change.tsv` records the earliest **observed** adjusted P below 0.10, its direction and all three decisions. A later reversal leaves the initial call intact. Rows lacking an earlier test receive a flag. A row without a hit is `none` when fully observed or `unresolved` when incomplete.
* `timing.tsv` reports first detections per hour, the share among all genes with a detection, and direction fractions among first detections at that hour. Zero denominators produce `NA`. `earlier_unavailable` counts first detections with gaps. These remain in observed counts. Timing is descriptive and does not establish onset or control error across time points.

**SKIP3** means a required file, permitted local runtime or dependency was unavailable. Read `WARNINGS.md`, restore the named prerequisite and retry in a new directory. If installation is prohibited, skip inference. **FAIL2** indicates invalid inputs or a failed fit. Check exact identifiers, replicate counts, units, normalization and dispersion support before retrying. Neither failure admits a comparison. Successful runs also document assumptions in `WARNINGS.md`.

## Reproducible controls

Use a writable scratch directory and an unused JSON path. The Python verifier uses the standard library and a separately launched direct R fit. It generates synthetic anonymous counts and has no download step.

```text
python -I -B -X utf8 docs/literature/nrsa/verify.py --source SCRATCH --java JAVA --jar JAR --rscript RSCRIPT --library PRIVATE_LIB --out NEW.json
```

The Windows defaults are `C:/Program Files/R/R-4.6.1/bin/Rscript.exe` and `SCRATCH/R-lib`. Each of two fits compares 482 rows and four samples with direct DESeq2, including means, fold changes, standard errors, statistics, raw and adjusted P, missing values, decisions, size factors and multipliers. With ratio normalization the synthetic profile gave 103 and 118 detections at the two respective cutoffs. Supplied divisors gave 105 and 117. Each fit had one unavailable adjusted P. The independent timing fixture has one, two and one first detections, including a prior gap. Separate controls require SKIP3 for an absent runtime and FAIL2 for a duplicate gene. These are software controls and do not estimate study effect sizes.
