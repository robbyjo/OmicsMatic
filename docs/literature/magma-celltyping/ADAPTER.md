# Run the original MAGMA.Celltyping association analysis

`magma-celltyping run` fits baseline MAGMA gene-property and competitive gene-set models with the original MAGMA.Celltyping 2.0.15 R methods. P035 used this R package to evaluate which cell types were enriched in psychiatric GWAS factors. It reports GRCh37, 1000 Genomes European LD and gene windows of 35 kb upstream and 10 kb downstream. The paper names the R package release. The runtime qualified here uses MAGMA 1.10. [Study Methods and code availability](https://www.nature.com/articles/s41586-025-09820-3) · [Pinned R methods](https://github.com/neurogenomics/MAGMA_Celltyping/tree/4e6725fe1a13a2f92836401139d9b013bc0a09f6)

## Inputs and command

Supply the original MAGMA `.genes.raw` and `.genes.out` from the same gene analysis. The raw file contains gene statistics and cross-gene LD needed for the regression. Match build, population and window widths to the inputs used to make those files. The window flags identify the existing inputs. To change the gene boundaries, produce new MAGMA gene results first. [Project MAGMA commands](../omics-2023-2026/MAGMA_WORKFLOWS.md)

Use an RDS containing an EWCE CellTypeDataset with a list entry per annotation level. The `specificity` matrix uses gene symbols in its rows and cell types in its columns. The default species is human. Supply `--ctd-species mouse` for a raw mouse reference so the original package converts its genes to human orthologues. Prepared matrices must already use human gene symbols. The package normally standardizes the selected level and prepares its specificity bins. With `--prepared-ctd true`, supply the existing `specificity_quantiles` matrix for linear regression, and `specificity_deciles` for top-decile analysis. The publication-era package maps the human genes to Entrez IDs using its distributed mapping.

```sh
java -jar omicsmatic.jar magma-celltyping run \
  --genes-raw factor.genes.raw --genes-out factor.genes.out \
  --ctd human-brain.rds --level 1 --mode both \
  --upstream-kb 35 --downstream-kb 10 --out factor-celltypes
```

The default `linear` mode performs positive-direction regression of gene association on specificity quantiles. Choose `top-decile` for a competitive test using each cell type’s most specific decile under the authors’ MAGMA model. `both` runs each original method. These selections describe available analyses. The P035 paper reports a competitive genome-wide regression and releases results from MAGMA and EWCE. Combining their adjusted P values is a separate `magma-celltyping combine-results` operation.

## Runtime

Use Linux with Rscript, MAGMA.Celltyping 2.0.15 and its R dependencies, plus the unmodified private MAGMA 1.10 executable. The default installation is `~/.local/opt/omicsmatic/magma-celltyping/2.0.15` with `bin/magma` and `Rlib`. Select a different installation using `--runtime-dir DIR`, or choose components independently with `--magma FILE`, `--rscript FILE` and `--r-library DIR`. A temporary private R cache points the authors’ executable lookup at the selected MAGMA binary. The manifest records the binary and scientific input SHA-256 digests. [Original source and runtime](ORIGINAL.md)

## Outputs and required actions

`results.tsv` contains each requested mode’s original cell-type statistics, including `OBS_GENES`, `BETA`, `BETA_STD`, `SE` and `P`. The original R function sums test counts using one-based positions in the selected list. The adapter passes the requested level as a single level. The original `level` field is one and `input_level` identifies the level in the supplied RDS. `original/` contains the MAGMA outputs, fitted covariate or gene-set inputs and per-mode tables. Read `runtime-versions.txt`, `runtime.log`, `analysis-status.json` and `manifest.yaml` for the software versions, run details and row counts.

**Exit 3 — skipped.** The warning names the missing file, R package, library or executable. Restore the named original data file or select the licensed local MAGMA installation and matching R package, then rerun with a fresh output directory.

**Exit 2 — failed.** Check the two original gene files and the selected CTD level, matrices, labels and gene overlap. Missing probabilities stay visible for a mode with reportable results. A requested mode with no reportable probability fails the analysis. Check `WARNINGS.md` and `runtime.log` for the exact cause. If present, `diagnostic-original/` contains the partial upstream products. Increase `--timeout-seconds` when a healthy job needs longer than the default 3,600 seconds.

The packaged Linux checks exercised five missing prerequisites, six analysis failures and one completed prepared-input analysis. All six top-decile AIBS rows agreed with the original MAGMA output for BETA, BETA_STD, SE and P. [Diagnostics](ADAPTER-DIAGNOSTICS.json) · [Replay script](../../../tools/literature/magma-celltyping/adapter_diagnostics.py)
