# Human gene expression with recount

[R015](https://doi.org/10.1038/s41588-026-02646-3) cites recount2 and reports recount v3.22. The [authors’ package list](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/README_Packages_and_Versions.md) also says 3.22. The [Bioconductor 3.22 manual](https://bioconductor.posit.co/packages/3.22/bioc/manuals/recount/man/recount.pdf) identifies the package as **recount 1.36.0**. The Java command follows this release and the [authors’ STEP1 script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP1.Process_Data/1.RemoveOutliers.R). The exact installed package in the study remains uncertain.

**Before running**, identify whether the matrix contains processed read counts or raw base-pair coverage. Converting processed counts again can change expression estimates. Inspect `WARNINGS.md` and `analysis-status.json`. SKIP3 means restore the missing input or skip this analysis. FAIL2 means correct invalid values, mismatched identifiers or an undefined filter. Retry in a fresh directory.

## Inputs and commands

Append either command after `java -jar omicsmatic-<version>.jar`. Both run entirely in Java on prepared, tab-separated text. Keep one biological cohort and region per run.

```text
recount quantify --counts assay.tsv --genes genes.tsv --samples samples.tsv --denominator numMapped --out expression
recount cotwas --counts assay.tsv --genes genes.tsv --samples samples.tsv --out selected
```

* **Assay** starts with `gene` followed by unique sample IDs. Use one row per unique gene ID and finite nonnegative values. Missing values are not accepted.
* **Genes** requires `gene` and `Length` in base pairs. Supply the actual feature length used for quantification. For `cotwas`, also supply `gencodeID` and `Symbol`. The original row IDs must encode the study’s identifier as their second pipe-separated field.
* **Samples** requires `sample` and, for `--denominator numMapped` or `cotwas`, the positive study library size `numMapped`. Metadata IDs must match the assay exactly. Row order is immaterial. The sample file is optional only for processed counts with the default sum denominator.

The `quantify` command supports the following conversions. Select one with `--mode`. Use the same reference and unit conventions for every sample.

| Mode | Input and corresponding operation |
| --- | --- |
| processed | Use counts as supplied. This is the default. |
| reads | Raw coverage and `auc`, `mapped_read_count`, `paired_end` for [read_counts](https://github.com/bioc/recount/blob/42cbd6efbae52e004a42db5399349a3a1cb2618f/R/read_counts.R). Divides by mean covered length accounting for pairing. |
| auc | Raw coverage and `auc` for [scale_counts](https://github.com/bioc/recount/blob/42cbd6efbae52e004a42db5399349a3a1cb2618f/R/scale_counts.R) with the AUC method. |
| mapped | Raw coverage and `avg_read_length`, `mapped_read_count`, `paired_end` for scale_counts with the mapped_reads method. |

Use true or false for paired_end. Reads mode preserves fractions by default. Both scaling modes round to nearest even by default and use `--target-size 40000000`. Mapped scaling takes `--read-length 100` as the default target read length. Override rounding in conversion modes with `--round true` or `--round false`. A user-supplied denominator must correspond to the same count units.

[getRPKM](https://github.com/bioc/recount/blob/42cbd6efbae52e004a42db5399349a3a1cb2618f/R/getRPKM.R) divides counts by feature length in kilobases and library size in millions. `--denominator sum` defaults to the column sum after conversion. The study used `numMapped`. [getTPM](https://github.com/bioc/recount/blob/42cbd6efbae52e004a42db5399349a3a1cb2618f/R/getTPM.R) normalizes each RPKM column to one million. A retained column with zero RPKM total gives NaN for TPM and a warning.

## Study-specific selection

`cotwas` takes already selected participants and processed counts. Supply the input after eligibility and genotype-matching checks. The methods text describes gene thresholds before sample filtering. The released script computes sample distances first and applies an additional median filter. The command uses the script order.

1. Compute RPKM with `Length` and `numMapped`, then log2(RPKM + 1). Average each sample’s Euclidean distances to all samples across all genes, including the zero distance to itself. Remove samples with absolute z-score above 3.
2. Among remaining samples, require median RPKM ≥ 0.1 and at most 20% zeros. Standardize passing medians with sample standard deviation and retain absolute z-score strictly below 3. A zero or undefined standard deviation prevents selection.
3. Extract field two from the pipe-separated passing row IDs. Select all source rows whose `gencodeID` belongs to that set. This can reintroduce rows with matching identifiers. A warning flags changed decisions. Exclude symbols beginning with `MT-` before calculating TPM.
4. Review `samples.tsv` for mean distances, z-scores and exclusions. In `genes.tsv`, distinguish expression thresholds from final membership. Quantify reports the threshold flags without filtering the matrix.

The commands write `rpkm.tsv`, `tpm.tsv` and their `log2-` counterparts using log2(value + 1). Quantify also writes `counts.tsv` with the chosen conversion. Study matrices contain retained rows and columns. Outputs preserve input order. The study path ends before cell proportion estimation, covariate residualization and predictive modeling.

## Reproduce the comparisons

Run [verify.py](recount/verify.py) with Python 3.11+, `--java EXE --jar FILE --source DIR --work NEW --receipt NEW.json` and optionally `--rscript EXE`. Install SummarizedExperiment, matrixStats and limma for R. The verifier uses DIR/rlib if present. In DIR place the four linked R sources with their original filenames and the STEP1 script as `step.R`. The verifier checks SHA-256 before loading any code.

The test evaluates the original four R functions on a synthetic RangedSummarizedExperiment. It runs the author’s calculation expressions after resolving the namespaced getRPKM call to the pinned function. It skips private files, plots and demographic selection. The test compares all seven general quantification settings and the source-ordered filter, including sample distance, zero-count, median, gene membership and log-transformation checks. The reference comparison checked 78,463 fields on 96 genes and 21 samples. The study branch retained 92 genes and 20 samples. No restricted cohort data were analyzed.
