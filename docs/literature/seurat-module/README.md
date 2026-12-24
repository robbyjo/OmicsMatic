# Seurat module scores in Java

For S and G2M scores, predicted phase and the continuous score difference, use [cell-cycle scoring](cell-cycle.md). The cycle command reports missing markers and chooses its default control count from the supplied list lengths.

Use `seurat-module` to calculate a per-cell expression signature on **one supplied normalized layer**. Each score is the mean across the signature genes minus the mean across a unique set of controls matched by average expression. A score depends on the other cells and features in the analysis. Keep the assay, normalization, feature pool, input order, bin count, control count and seed with every comparison.

[Seurat's AddModuleScore reference](https://satijalab.org/seurat/reference/addmodulescore) describes this statistic. This implementation follows the [Seurat 5.6.0 source](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/utilities.R#L299-L439) with the full supplied feature pool, no clustering and no synonym lookup. The command uses Java alone. The [previous Seurat integration](../SEURAT_CATALOG_INTEGRATION.md) covers other preprocessing and analysis tasks. UCell rank scores require a separate method.

## Run the command

```sh
java -jar omicsmatic.jar seurat-module --expression data.tsv.gz --modules modules.tsv --nbin 24 --ctrl 100 --seed 1 --out scores
```

Substitute your JAR path and choose a new output directory. Both tables use tabs and can be gzip compressed with the `.gz` suffix.

- **Expression** starts with `gene` followed by distinct cell identifiers. Supply at least two cells and one row per distinct feature. Use the same numeric matrix you would supply as the normalized data layer, including zeros. Use enough significant digits to preserve ties and ordering. Every value must be finite. The command makes two passes and keeps per-gene means and per-module cell totals in memory.
- **Modules** has columns `module` and `gene`. One row assigns one gene to one signature. Use exact names, with no duplicate pair. A gene can belong to several signatures. The first occurrence of each module sets its position in the output. Preserve gene order within each signature. Reserve `cell` for the output identifier.

For example, an input definition for two small signatures could start with

```tsv
module	gene
Bcell	MS4A1
Bcell	CD79A
Tcell	CD3D
Tcell	CD3E
```

Supply the entire feature pool in the expression file. The four listed genes alone cannot support the default 24 bins and 100 controls per feature. Defaults use seed 1. Changing any parameter, the included cells or the pool can change the results.

## Interpret the output

**scores.tsv** has one row per cell and one column per module. **bins.tsv** records each input feature's mean and one-based expression bin. **controls.tsv** records each module's unique controls in selection order with one-based rank. Read **manifest.yaml** for input hashes, control overlaps and settings.

The method stably orders average expression, adds tiny seeded normal perturbations when assigning quantile bins and samples within each bin without replacement for each signature gene. Controls are deduplicated in first-draw order within a signature. A signature member can be a control. Check `in_module` and the overlap warning before interpreting small pools. The Java command accumulates selected rows in file order. Floating-point rounding can differ from summation in draw order. Exact input and R sampling conventions matter.

**Warnings and recovery**

- **SKIP3** indicates a missing file. Restore it and retry in a new output directory.
- **FAIL2** withholds scores. Check **WARNINGS.md** and **analysis-status.json**. Correct missing, repeated or inconsistent names and invalid expression values. Java requires complete signatures. Decide explicitly whether a reduced signature is appropriate and document omitted genes before submitting another table.
- Undersized bins, nonunique quantile cut points and degenerate control sets need attention. Check the feature pool first. If scientifically justified, reduce `--nbin` or `--ctrl` and disclose the change. The command rejects singleton sampling bins and a single unique control. It does not normalize counts, translate aliases, join assay layers or fit a statistical test.

## Paper evidence

The current catalog includes uses of AddModuleScore in [P051](https://doi.org/10.1038/s41586-025-09807-0), [P094](https://doi.org/10.1038/s41588-026-02748-y), [P160](https://doi.org/10.1038/s41588-025-02352-6) and [P167](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597830/). These cover different inputs including accessibility and spatial expression. Historical Seurat versions and individual study pipelines need separate checks.

**P167 table numbering differs between the Methods and the [deposited workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597830.1/41588_2025_2353_MOESM4_ESM.xlsx).** The Methods point to state signatures in Tables 6 and 9. Those sheets hold differential expression and cell proportions. The extractor uses the four explicitly labeled columns in Tables 8 and 11. Table 4 contains the assay panel. The in-house lineage lists remain unresolved. The study reports Seurat 5.0.1. Its original CosMx data and processing are outside this comparison.

| Workbook signature | Sheet | Members | Present after five-cell filter | Present in full pool |
|---|---|---:|---:|---:|
| G1/S signature | 8 | 4 | 4 | 4 |
| G2/M signature | 8 | 10 | 9 | 10 |
| Cytotoxic signature | 11 | 10 | 10 | 10 |
| Exhaustion signature | 11 | 14 | 13 | 14 |

HMGB2 and GNLY each belong to two signatures. The 38 entries cover 36 distinct genes. The comparison used an independent human PBMC example from [SoupX 1.6.2](https://cran.r-project.org/package=SoupX). Of 33,694 genes in 2,170 cells, 13,964 had nonzero counts in at least five cells. That filter removed UBE2C (three cells) and VCAM1 (zero cells). The comparison script records coverage before subsetting. It repeats the calculation on all 33,694 genes to retain every membership. Each matrix is log-normalized separately with Seurat defaults. Seurat converted the sparse matrices to compressed columns and changed underscores to dashes in 15 full-pool feature names during object creation. None of the four lists required that transformation. Java preserves the normalized layer identifiers it receives.

## Repeat the comparison

The [verification scripts](../../../tools/literature/seurat-module) require Python 3, R with Seurat 5.6.0 and SeuratObject 5.4.0, and a Java runtime. The checks used R 4.6.1 with Mersenne-Twister, inversion normals and rejection sampling. Download the original workbook above and extract `data/PBMC_sc.RData` from [SoupX 1.6.2](https://cran.r-project.org/src/contrib/SoupX_1.6.2.tar.gz) or its [CRAN archive](https://cran.r-project.org/src/contrib/Archive/SoupX/SoupX_1.6.2.tar.gz). The expected SHA-256 of the RData file is `6ce9a1348e8e8e2a578388a1b506c862cd96e7da67f26b3a308b3e762e13217e`. Run from the repository root with the input files in the current directory. Replace the Java and JAR paths.

```sh
python tools/literature/seurat-module/signatures.py 41588_2025_2353_MOESM4_ESM.xlsx signatures.tsv
Rscript --vanilla tools/literature/seurat-module/compare.R /path/to/java /path/to/omicsmatic.jar PBMC_sc.RData signatures.tsv comparison
```

Inspect `comparison.tsv` and the per-case `coverage.tsv` files. The script calls the installed Seurat object method directly. Seurat returns only the scores. The script also replays binning and control selection in R, verifies this replay against the original scores and checks the Java bin assignments and ordered controls exactly. In addition to the two PBMC pools with default settings, [pbmc_small](https://satijalab.github.io/seurat-object/reference/pbmc_small.html) tests 230 features, 80 cells, overlapping signatures, five bins, ten controls and seed 42. Across all three comparisons the check covers 17,520 scores and requires a maximum absolute score discrepancy of at most 1e-12. Both packages matched the R replay for all 7,122 ordered control entries. The largest absolute score difference from Seurat was 2.45e-15 or less. These checks concern software behavior on PBMC inputs.
