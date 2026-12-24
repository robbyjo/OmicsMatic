# Cell-cycle scoring in Java

Use `seurat-module cycle` to calculate S and G2M scores and a predicted phase for each cell in **one supplied normalized expression layer**. This command also reports the S minus G2M difference as a possible continuous covariate. It does not remove cell-cycle effects. Decisions about regression depend on the biological question. See the [Seurat scoring reference](https://satijalab.org/seurat/reference/cellcyclescoring) and [scoring and regression vignette](https://satijalab.org/seurat/articles/cell_cycle_vignette).

## Run

```sh
java -Xmx1g -jar omicsmatic.jar seurat-module cycle --expression data.tsv.gz --modules phases.tsv --out result --no-config --no-log
```

Use your JAR path and a new output directory. This command needs Java alone. Both input tables are tab-separated and accept gzip compression with the `.gz` suffix.

- The expression header starts with `gene` followed by distinct cell identifiers. Supply all pool genes, one per row, with a finite value for each cell including zeros. Supply at least two cells. Preserve the layer, cell and gene order, and numeric precision used by the reference analysis.
- The feature table has columns `module` and `gene`. Use exactly two names, `S` and `G2M`. Provide one feature per row. Preserve the intended order within each phase. Use exact names without surrounding spaces. A gene may occur in both lists. A repeated pair is an error. Each list must match at least two distinct rows.
- Default options are `--nbin 24` and `--seed 1`. Omit `--ctrl` to use the smaller of the two **supplied** list sizes, determined before dropping unavailable genes. Supply a positive `--ctrl` to choose an explicit number of controls per feature. The example below exports the full updated human lists from an existing Seurat installation. Use the marker definitions appropriate to the tissue, species and release.

```r
library(Seurat)
genes <- cc.genes.updated.2019
phases <- rbind(data.frame(module = "S", gene = genes$s.genes),
                data.frame(module = "G2M", gene = genes$g2m.genes))
write.table(phases, "phases.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

## What to check first

**Read analysis-status.json and WARNINGS.md when present.** If the command fails, ignore any partial files.

- **SKIP3** means a required file is missing. Restore the file and retry in a fresh directory. Skip the analysis if the necessary files cannot be obtained.
- **FAIL2** means the analysis failed. Check names, duplicate rows, finite measurements, control pool and available memory. Bins must have enough members for sampling without replacement. Review the scientific impact before changing a parameter.
- **Missing features** are recorded in `features.tsv` with `present=false`. Review every omission. The command uses the remaining exact matches without synonym substitution. Plain [module scoring](README.md) requires complete lists.
- **Overlapping controls** can occur because the whole input layer is the pool. Review `in_module` in `controls.tsv`, especially for small panels. Check `bins.tsv` and `manifest.yaml` for the expression bins, actual control count and input hashes.

`scores.tsv` preserves the input cell order. A phase score is the mean expression across matching features minus the mean across the distinct sampled controls. The S list is evaluated before G2M regardless of the order of the two groups in the file. The command accumulates feature values in signature order and controls in first-draw order. This matters for exact comparisons to zero and for ties. Two matrix passes avoid retaining the entire layer. Cycle mode stores selected nonzero entries, approximately 12 bytes per entry plus array and index overhead. Dense panels or larger cohorts may need a higher Java heap limit.

| Condition in order | Phase |
| --- | --- |
| Both scores strictly negative, including a negative tie | G1 |
| Equal nonnegative scores, including two zeros | Undecided |
| S.Score greater than G2M.Score after the first two checks | S |
| Remaining cells | G2M |

`CC.Difference` is S.Score minus G2M.Score. It is an additional output. Preserve the scores and the Undecided category. Phase calls alone do not establish proliferation, quiescence or a biological mechanism. The command does not alter identities, merge assays, normalize the input layer, regress covariates or cluster cells. Java callers can use `SeuratCellCycle.score` for a complete pair of zero-based index lists and `SeuratCellCycle.Assignment` for two precomputed scores.

## How the papers used Seurat

| Study | Reported operation | Scope of the check |
| --- | --- | --- |
| [P134, Nature Genetics](https://doi.org/10.1038/s41588-026-02714-8) | Figure 5e shows predicted phases for KP4 cells alongside a protein activity analysis. | An independent calculation on the deposited RNA layer. The original Seurat version, phase parameters and per-cell labels were unavailable for direct comparison. |
| [P182, AJHG](https://doi.org/10.1016/j.ajhg.2024.10.019) | The authors report CellCycleScoring in Seurat v3 before their description of log normalization and covariate adjustment. | The reported v3 release and input layer cannot be inferred more precisely. Settings for a separate module analysis are not assumed here. |
| [P046, Nature](https://doi.org/10.1038/s41586-026-10987-6) | The study describes regression of S and G2/M markers in Seurat 5.4.0. | The continuous scores can supply covariates. This comparison does not establish the authors' exact scoring procedure or reproduce regression. |

The [GSE312315 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312315) links [GSM9343186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9343186) to P134. The comparison retains all 9,511 deposited cell identifiers. It uses the 36,601 Gene Expression rows only. The [extraction script](../../../tools/literature/seurat-module/kp4.py) verifies the three file hashes, modality order and matrix dimensions. It excludes 111,870 peak rows. The comparison script uses R's `make.unique` on gene symbols and records all identifiers, including 10 renamed duplicates. It then applies Seurat LogNormalize with scale factor 10,000 and the 2019 updated human sets. These are independent comparison choices. Cell Ranger is not run.

## Repeat the software comparison

See [comparison results](CELL-CYCLE.json). The comparator uses R 4.6.1, Seurat 5.6.0, SeuratObject 5.4.0, Matrix and ggplot2. Java does not load these packages. The [verification script](../../../tools/literature/seurat-module/cell-cycle.R) compares every phase, both scores and the score difference to the original function. It separately reconstructs and checks every bin and ordered control list against the original scores. The numerical tolerance is 1e-12 and phase labels must agree exactly.

Download the three compressed files in the [NCBI supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9343nnn/GSM9343186/suppl/) into `geo`. Follow the [PBMC instructions](README.md#repeat-the-comparison) to obtain `PBMC_sc.RData` from SoupX 1.6.2. Run these commands from the repository root using new output directories. Substitute the executable and package paths for your environment.

```sh
python tools/literature/seurat-module/kp4.py geo kp4
Rscript --vanilla tools/literature/seurat-module/cell-cycle.R prepare kp4 PBMC_sc.RData reference
Rscript --vanilla tools/literature/seurat-module/cell-cycle.R check /path/to/java /path/to/omicsmatic.jar reference comparison
```

The two small cases test partial feature lists with both automatic and explicit control counts. The full PBMC example lacks PIMREG and JPT1. The KP4 example includes all 97 features. These diagnostics do not validate every Seurat release or reproduce the paper figures. The [3.2.3](https://github.com/satijalab/seurat/blob/v3.2.3/R/utilities.R#L448), [5.4.0](https://github.com/satijalab/seurat/blob/v5.4.0/R/utilities.R#L616) and [5.6.0](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/utilities.R#L650) scoring wrappers matched in the source review. The execution comparison used 5.6.0 only.

## Check ties separately

The [six-cell boundary comparison](../../../tools/literature/seurat-module/cell-cycle-boundaries.R) includes a tied negative pair, a tied positive pair and two zeros. Run it with fresh output paths.

```sh
Rscript --vanilla tools/literature/seurat-module/cell-cycle-boundaries.R /path/to/java /path/to/omicsmatic.jar boundary
```

The negative tie produced G1. The other two ties produced Undecided. The real-data checks also retained the control overlaps reported by the software. In KP4, 27 of the 3,665 module-control pairs include a member of the corresponding signature. Removing those pairs would change the calculation.
