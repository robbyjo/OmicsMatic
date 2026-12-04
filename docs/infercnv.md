# inferCNV expression-based copy-number profiles

The `infercnv` command runs the original R package on a genes-by-cells count matrix, a gene-position table and annotated cell groups. It supports Broad inferCNV 1.3.3 and Bioconductor infercnv 1.14.2. Select the release and reference population that match your analysis. [Original software and documentation](https://github.com/broadinstitute/infercnv/wiki/Running-InferCNV) · [Uses in the two catalog papers](infercnv-studies.md)

```sh
java -jar omicsmatic-0.4.1.jar infercnv --edition 1.14.2 \
  --counts counts.mtx.gz --format mtx --features genes.txt --cells barcodes.txt \
  --annotations cell-groups.tsv --gene-order grch38-gene-order.tsv \
  --reference-groups normal-groups.txt --hmm true --hmm-type i6 \
  --threads 4 --seed 3241 --out cnv-run
```

## Inputs and model settings

- **Counts.** Supply finite, nonnegative measured counts. TSV input has cell identifiers across the header and gene identifiers in the first column. Matrix Market input requires `--features` and `--cells` with one unique identifier per line in matrix order. Both count formats support gzip. Supply count-scale input for the selected analysis.
- **Annotations and positions.** The annotation file contains two tab-separated columns, cell and group. The headerless gene-position file contains gene, chromosome, start and end. Match the assembly and gene identifiers used for the counts. The original constructor selects the annotated cells, intersects measured genes with the gene positions and applies its version-specific filters.
- **Baseline.** List reference group labels exactly as they appear in the annotation, one per line. To run the original all-cell baseline, explicitly supply `--all-cells-reference true`. In that mode the original object can classify every cell as an observation.
- **Model.** Unspecified arguments take their selected package's defaults. Both versions default to cutoff 1, a 101-gene window, denoising off and HMM off. Enabling the six-state model requires `--hmm true`. Version 1.3.3 defaults to sample-level analysis and 1.14.2 to subclusters. Version 1.14.2 also defaults to a minimum of 100 counts per cell at construction. Version 1.3.3 omits that filter by default.
- **Output and execution.** Use `--no-plot true` to suppress native heatmap plotting, `--export-expression true` to emit a compressed fitted expression matrix and `--seed N` for an explicit R seed. The original package can draw further random numbers during HMM simulation and Bayesian filtering. Record the R version, runtime libraries and thread count when comparing fits. `--scipen 100` applies the package's recommended R formatting setting for subcluster labels.

## Results

`results/upstream/` contains the original package output, including the fitted S4 object `run.final.infercnv_obj` and any native HMM predictions or Bayesian products. `genes.tsv` preserves fitted genomic order. `cells.tsv` gives each fitted cell's original reference or observation group. `runtime.json` records the R and package versions, supplied analysis settings, original formal defaults, fitted dimensions and native region table sizes. With expression export enabled, `results/expression.tsv.gz` contains the final gene-by-cell expression estimates. Continuous relative expression and discrete HMM state calls have different interpretations. The manifest records input and output hashes.

## Warnings and required actions

**Exit 3 means the run was skipped.** Read `WARNINGS.md`. Install the exact selected version of infercnv, its R dependencies, jsonlite and a compatible JAGS installation in an allowed environment. Select that installation with `--rscript /absolute/path/to/Rscript` and optionally `--r-library /absolute/path/to/R/library`, then rerun with a new output directory. For edition 1.3.3, the command prefers the compatible private R 4.0.5 installation at `~/.local/opt/omicsmatic/infercnv/1.3.3-r40/bin/Rscript`. It then checks `~/.local/opt/omicsmatic/infercnv/<edition>/bin/Rscript`, then the system search path. [Tested private runtimes and exact dependency locks](literature/infercnv/RUNTIMES.json) · [Current Bioconductor package](https://bioconductor.org/packages/infercnv) · [Historical Broad release](https://github.com/broadinstitute/infercnv/tree/infercnv-v1.3.3)

**Exit 2 means the analysis failed.** Check `WARNINGS.md` and `infercnv.log` for the original diagnostic. Inspect gene IDs and positions, annotation membership, runtime compatibility and available memory as indicated. If a native run failed after creating files, `incomplete-upstream/` retains those intermediate products. Check which step completed before interpreting any region table. Choose a new directory after correcting the cause. If the diagnostic mentions the `MCMC_inferCNV` factor slot, follow the historical runtime instructions below.

**Historical Bayesian filtering.** In the human control, 1.3.3 on R 4.2.3 decoded six-state HMM regions and then failed in the default Bayesian step when the original code assigned a character column to a factor slot. The same unmodified 1.3.3 source completed posterior filtering under R 4.0.5 with the historical factor setting. Select the qualified historical Rscript for studies requiring the posterior. Explicitly setting `--bayes-max-p-normal 0` disables that posterior filter and answers a different question. Read warnings on successful runs as well, particularly any warning about an empty HMM region table.

## Independent checks

In the public oligodendroglioma control, both original releases and the packaged command produced identical fitted values for all 2,198 genes in 48 cells. Each six-state comparison also matched all 36 regions and 2,829 gene-call rows. A separate legacy run completed the original Bayesian posterior, which changed six of the 36 regional states. Continuous analyses tested both named normal groups and the explicit all-cell baseline. [Exact inputs, comparisons and scope](literature/infercnv/PACKAGE-CONTROLS.json)
