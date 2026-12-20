# MAGMA.Celltyping

Use MAGMA.Celltyping to ask whether genes associated with a trait tend to be more highly expressed in particular cell types relative to other cell types. P035 used genome-wide psychiatric factor results with human fetal and adult brain references. It reported the two methods' adjusted probabilities separately and used their mean for its main cell-type comparisons. [Study](https://doi.org/10.1038/s41586-025-09820-3) · [250-paper source audit](SOURCE-ROLES.json)

| Task | Command | Inputs |
| --- | --- | --- |
| Prepare linear covariates and top-decile marker sets in Java | `magma-celltyping prepare-covariates` | Human specificity or binned matrices and the ordered HGNC–Entrez map. [Native guide](NATIVE.md) |
| Fit the original gene-property or competitive set model | `magma-celltyping run` | Original MAGMA gene statistics and LD-containing `.genes.raw`, plus an EWCE CellTypeDataset. [Adapter guide](ADAPTER.md) |
| Reproduce the reported MAGMA/EWCE average | `magma-celltyping combine-results` | Matched, separately adjusted probabilities from each method. [Combination guide](NATIVE.md#combine-adjusted-results-from-the-two-p035-methods) |
| Compare adjusted associations across models and test families | `magma-celltyping compare-associations` | Existing raw tests or adapter exports, a factor mapping and matched adjusted values. [Comparison guide](ASSOCIATIONS.md) |

## What was verified

- All six native covariate and set files matched the original R packages byte for byte across the human brain reference and a control with ties, sparse columns and duplicate labels. [Native numerical comparison](NATIVE-COMPARISON.json)
- The two source tables contain 210 fetal or adult cell-type–factor pairs. Recombination preserved all 23 reported average-FDR results below 0.05. The largest absolute difference from the printed averages was 0.00069. [Paper-table comparison](NATIVE-STUDY.json) · [All 210 combined results](STUDY-COMBINED.tsv)
- Six public psychiatric factor GWASs yielded 17,393 gene tests each. Across 30 directly comparable adult non-neuronal cell-type results, the published MAGMA table and a two-sided reanalysis shared eight significant calls. Six calls were specific to the published table and seven to the reanalysis. The paper’s exact cell-type objects and full correction sets were unavailable. [Study results and warnings](PAPERS.md)
- The canonical mouse-reference tutorial reproduced eight fields for all 110 published Alzheimer’s GWAS cell-type tests. Across six packaged and direct runs on human and mouse data, all 244 tests, 12 original MAGMA outputs and 12 prepared model-input files matched. A later preconverted mouse reference gave different probabilities; the guide identifies both inputs and their provenance. [Direct and packaged results](ORIGINAL-COMPARISON.json) · [Runtime reproduction](ORIGINAL.md)
- The software qualification uses MAGMA.Celltyping 2.0.15, EWCE 1.16.0 and MAGMA 1.10. The paper explicitly identifies the two R package versions. A new installation can check them with `packageVersion("MAGMA.Celltyping")` and `packageVersion("EWCE")`. Twelve focused tests exercised the native and original command paths. [Build](BUILD.json) · [Packaged diagnostics](ADAPTER-DIAGNOSTICS.json)

**Warnings and next steps.** Exit 3 identifies a skipped analysis and names the file or runtime to restore. Exit 2 identifies a failed analysis. Inspect `WARNINGS.md` and the original runtime log, correct the indicated inputs, and choose a fresh output directory. When comparing a new analysis to P035, verify the expression reference, cell labels and gene-window settings, and distinguish the original method's test direction from the paper's supplementary-table description. [Original workflow](ADAPTER.md)

**Large sample-size warning.** Original MAGMA 1.10 printed incorrect mean sample sizes for two of the large factor gene sets. The source GWAS sample sizes were 1,637,337 and 2,168,621. In a controlled rerun, all 30 cell-type fit rows were identical after changing only the constant sample-size field. Use the GWAS metadata for sample sizes in any report. [Control record](STUDY-N-HEADER.json)
