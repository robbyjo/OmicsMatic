# BayesPrism 2.0 bulk RNA deconvolution

The `bayesprism deconvolve` command runs the original R package on human single-cell and bulk count matrices. It implements the marker selection, model construction, reference update and posterior cell-type fraction estimates used in the [gut atlas study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) and its [released notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/5_Bulk_deconvolution/01_BayesPrism_panGI_bulkdeconvolution_rl20.ipynb#L906-L915). The command starts with labeled count matrices. Cohort collection, label transfer, batch correction, downstream disease comparisons and plotting remain separate steps.

**SKIP3** means a file, Rscript or the required R package is unavailable. Restore the file or install the specified version and dependencies in your R library where permitted. The command does not install software. **FAIL2** means validation or execution failed. Check `WARNINGS.md`, correct the indicated issue and choose a new output directory. An unavailable or failed fit leaves no fraction table. A successful fit can still carry warnings. Inspect `engine.log` and the retained marker panel before interpreting results.

## Install the tested provider

Use [BayesPrism revision 9204486](https://github.com/Danko-Lab/BayesPrism/tree/920448674d5a9939c80ad63e6e573d34b5723abb/BayesPrism), which declares version 2.0. The paper names this version without specifying an exact commit. Use a separate R library and point `R_LIBS_USER` to it. Install the dependencies and package from a local copy of the pinned source, for example in R with that library on the search path.

```r
lib <- Sys.getenv("R_LIBS_USER")
stopifnot(dir.exists(lib))
install.packages("BiocManager", lib=lib, repos="https://cloud.r-project.org")
BiocManager::install(c("snowfall","NMF","gplots","scran","BiocParallel","knitr"),
                     lib=lib, ask=FALSE, update=FALSE)
install.packages("BayesPrism/BayesPrism", repos=NULL, type="source", lib=lib)
stopifnot(as.character(packageVersion("BayesPrism")) == "2.0")
```

On the test Windows machine, help-page generation failed with an embedded NUL in an Rd bibliography. For this case, copy the package directory into a separate temporary directory, leaving out only its `man` directory. Install from that copy with `INSTALL_opts=c("--no-help","--no-docs","--no-html")`. All 15 R source files and package annotations were retained byte for byte. Version checking does not establish the exact commit of a user installation.

## Run

```sh
java -jar omicsmatic-0.4.1.jar bayesprism deconvolve \
  --reference cells.tsv --mixture bulk.tsv --markers r046 \
  --rscript Rscript --seed 123 --out gut-model
```

Supply uncompressed, unquoted UTF-8 tab-separated matrices with unique row IDs, distinct gene columns and nonnegative integer counts. Use anonymous labels. The output and log may contain sample or state names. Each reference state must map to exactly one type. Supply at least two types. The same label can serve as both type and state, as in the released notebook.

* `cells.tsv` begins with `cell_id`, `cell_type`, `cell_state`. The remaining columns are genes, with one cell per row.
* `bulk.tsv` begins with `sample_id`, followed by the full bulk gene panel, one sample per row. Gene order can differ. Use the same gene identifiers as the reference. Preserve all bulk genes for the original outlier denominator.
* `--markers prepared` (default) accepts an already filtered reference. Use `--markers r046` for the full reference. This mode uses the provider's human gene lists and protein-coding filter, excludes ribosomal groups, mitochondrial genes, MALAT1 and sex chromosome groups, and applies the notebook's five-cell threshold. Differential tests use genes seen in more than three cells, a pseudocount of 0.1, the 50-cell cutoff, maximum P of 0.05 and minimum log fold change of 0.1. The notebook spells the argument `psuedo.count`. This adapter uses the [actual 2.0 formal parameter](https://github.com/Danko-Lab/BayesPrism/blob/920448674d5a9939c80ad63e6e573d34b5723abb/BayesPrism/R/process_input.R) `pseudo.count`.
* BayesPrism uses count input, no malignant key, and removes genes exceeding 1% of a bulk sample's counts in more than 10% of samples. It aligns shared genes by name. The adapter checks the retained genes independently and requires at least two. Fewer than 100 shared genes warrant careful review.
* Sampling uses one worker, a default seed of 123 and the package defaults of 1,000 iterations, 500 burn-in and thinning by two. The notebook used 20 workers for marker testing and 50 for deconvolution. Use `--timeout` in seconds to change the default 86,400-second limit. The dense matrices and posterior arrays need enough RAM for the entire fit.

## Read the results

`fractions.tsv` contains the final posterior means, one bulk sample per row and one column per cell type. `initial-states.tsv` contains the first-stage state means. Java checks sample identities and order, label sets, finite values in [0,1] and sums within 10⁻⁸ of one. Inspect `markers.tsv` before intersection and `genes.tsv` after filtering. `runtime.tsv`, `deconvolve.R` and the manifest document the provider, settings, input hashes and driver. Incomplete cell-type coverage or mismatched tissues can bias the estimates even when all checks pass.

## Verification

[Comparison record](literature/bayesprism/comparison.json) · [Reference R](literature/bayesprism/reference.R) · [Verifier](literature/bayesprism/verify.py)

With Python 3.11+ and assertions enabled, run the verifier from the repository root, passing executable and JAR paths. Repeat with `--markers prepared` and new work and receipt paths.

```sh
python3 docs/literature/bayesprism/verify.py --java "$JAVA" --jar "$JAR" \
  --rscript "$RSCRIPT" --rlib "$R_LIBS_USER" --markers r046 \
  --work test-r046 --receipt test-r046.json
```

The comparison used synthetic mixtures and four reference states grouped into three types. Both modes compare initial state and final type fractions, including a bulk outlier and mismatched gene panels. No original participant data were analyzed. The test used R 4.6.1 and scran 1.42.0. Warnings included package builds for R 4.6.2, namespace conflicts, locale settings, a pseudo-minimum check on synthetic reference profiles and Windows parallelism and deprecated scran calls during marker testing. Retain the warnings when evaluating compatibility with a new environment.
