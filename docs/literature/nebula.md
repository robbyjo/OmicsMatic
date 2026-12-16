# Nebula mixed models for one prepared human cell type

R045 covers the PTSD versus control and MDD versus control contrasts in the [Nature study](https://doi.org/10.1038/s41586-025-09083-y). The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) give the offset weights and package version. The authors' [analysis script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/NEBULA_DEG.R) fixes the filtering order, covariates and reporting rule.

```sh
java -jar omicsmatic.jar nebula prepare --condition PTSD --cells cells.tsv --counts counts.tsv --out prepared
java -jar omicsmatic.jar nebula fit --condition PTSD --cells cells.tsv --counts counts.tsv --rscript Rscript --out fitted
```

Supply the same original inputs to either command. Use a fresh output directory for each run. Change `PTSD` to `MDD` for the second comparison. Java preparation runs independently of R. The fit command repeats preparation and calls [nebula 1.5.3](https://cran.r-project.org/src/contrib/Archive/nebula/nebula_1.5.3.tar.gz). Install its declared CRAN and Bioconductor dependencies, including Seurat and SingleCellExperiment, then use `R CMD INSTALL nebula_1.5.3.tar.gz` with a suitable C++ toolchain. Set `R_LIBS_USER` to the library visible to the selected Rscript. The archive SHA-256 is `764e6a1f775ccc2192990807a0ea8a75db3ebcf8ff5d807375523fa1096785aa`. The study script SHA-256 is `4023c7554595eb628000aeb2dc7fb741683a235b9aa8e2ba4fe33f3455098192`.

## Input and interpretation

- Supply UTF-8 TSV or TSV.gz. The first column of the counts file is `gene` with unique protein-coding gene identifiers. Each subsequent header is one unique barcode. Values are raw nonnegative integer counts. Provide the protein-coding selection upstream.
- The cells table needs `barcodekey`, `Channel`, `AgeDeath`, `Sex`, `Race`, `PMI`, `RIN`, `Condition`, `nCount_RNA`, `nFeature_RNA`. Use one row per count column in identical order. Supply channels sorted as text and consistent subject covariates within channels. Use `CON` and exactly one diagnostic group. Provide the original positive integer library metrics used for the offset. They are never inferred from the subset of genes.
- `detection.tsv` records the number of cells with nonzero counts per gene in each group. A gene passes if either count reaches the corresponding group size times 0.2 rounded down. This uses the script's floor rule even for a fractional cutoff. Only then are channels with fewer than 30 cells dropped. See `channels.tsv` for every channel and `cells.tsv` for retained barcodes, covariates and offsets. `counts.tsv` stores nonzero entries indexed from one in retained gene and retained cell order. These outputs contain sample-level information and should stay in authorized storage.
- The study offset is 0.8 times RNA depth plus 0.2 times the number of detected features. `--ratio` accepts a numeric depth weight in [0,1]. Changing it departs from the study setting. The adapter supplies a numeric ratio because the authors' argument parser declares a character value. Input order checks avoid reassigning sorted channel labels to unsorted cells.
- The original package fits NBGMM with channel random effects, kappa 800, cutoff_cell 20 and fixed effects for age at death, sex, race, PMI, RIN and condition. Supply a full-rank design. The adapter uses one core for reproducibility. The script requested five. `results.tsv` contains the package summary, subject and cell overdispersion, convergence codes and algorithm. Genes filtered internally by Nebula retain their original position in the detection report. Use the returned gene identifiers for joins.
- BH correction applies to the selected condition within this fit. The significance flag uses adjusted P below 0.1 and absolute returned log coefficient above `log2(1.2)`, exactly as coded in the authors' script. The coefficient itself stays on its original scale. Treat this as a script-specific threshold. Review missing estimates and convergence codes at or below −20 before interpreting any flagged genes.

**SKIP3** means an input or the pinned runtime is unavailable. Restore the file or install the exact package with dependencies. **FAIL2** indicates a malformed input, invalid design or failed run. Check `WARNINGS.md`, correct the reported issue, and increase `--timeout` beyond the default 3,600 seconds if necessary. Neither outcome publishes result tables. On success review `provider.log`, `versions.txt` and any warnings.

## Reproduce the comparison

```sh
python3 docs/literature/nebula/verify.py --java java --jar omicsmatic.jar --rscript Rscript --work synthetic --receipt nebula-check.json
```

Use Python 3.11 or later and fresh output paths. The verifier independently prepares two synthetic contrasts in [R](nebula/reference.R), runs the original package and compares every reported column and both Java preparation paths. It also checks missing runtime and invalid ratio handling. This tests prepared matrix analysis. Seurat object loading, author-specific gene annotations, plots and the original participant-level results are outside this check.
