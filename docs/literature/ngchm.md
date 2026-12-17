# Interactive heat maps for fitted inferCNV data

[P225, Dias et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339625/) generated interactive maps with **NGCHM 0.13.0** and **infercnvNGCHM 0.1.1** after inference with inferCNV 1.14.2. This command runs those two heat map implementations and the Java ShaidyMapGen renderer. The paper leaves the renderer build and display options unspecified. The checked renderer reports ShaidyR 2.2.1.

## Render and inspect

Use the trusted final object and observation grouping table from the same run of `infercnv --edition 1.14.2`. Preserve the original row names and the four data columns written by inferCNV. Use only trusted R serialization files and libraries.

```sh
java -jar omicsmatic.jar ngchm infercnv \
  --object fit/results/upstream/run.final.infercnv_obj \
  --groups fit/results/upstream/infercnv.observation_groupings.txt \
  --rscript /path/to/Rscript --r-library /path/to/runtime/Rlib \
  --source /path/to/runtime --out map
```

Open `map/infercnv.ngchm` locally in the [standalone viewer](https://www.ngchm.net/Downloads/). **Keep the file private.** It contains cell IDs, labels and fitted values. The map uses the existing observation grouping order, reversed below the references. Chromosome breaks, annotation and dendrogram bars come from the Broad adapter. It does not rerun copy-number inference or clustering. Check `display-order.tsv`, `gene-order.tsv`, `renderer.log` and `render.json` before interpretation. The renderer rounds some color limits and can warn about missing captions or generic linkouts.

The default center is 1. The default endpoints average each gene's minimum and maximum over cells. To specify limits use, for example, `--low 0.7 --center 1 --high 1.3`. Require strictly increasing thresholds. The default `--title NGCHM` can be changed to a short ASCII identifier beginning with a letter. Use `--timeout 7200` to set the time limit in seconds.

**SKIP3** means an input, runtime or dependency is unavailable. Install only where permitted. Otherwise skip the analysis. **FAIL2** means a validation or renderer error. Read the diagnostic, correct the problem and use a new output directory. Failed runs retain diagnostics and exclude the heat map.

* Use at least two reference and two observed cells, distinct named groups and a finite matrix with contiguous chromosome blocks. Match the matrix gene names and position rows exactly. Ensure dense matrix conversion fits in memory.
* The original adapter assigns observation annotations by position. If the resulting labels disagree with the object's per-cell group assignments, the command rejects the map. Check cell order and the grouping file. Never rename cells to force a match.
* If R reports a missing class for a fitted object, use the library that produced the fit. If Java fails to find intermediate files, choose a short local temporary directory without spaces for R.

## Prepare a private runtime

Use R 4.6.1 and JDK 21 as in the test. Download these archives into a new directory and preserve line endings when extracting. The source files are checked by SHA-256 before running. No upstream binaries or package files are bundled.

| File | Download and version |
| --- | --- |
| `NGCHM.zip` | [NGCHM 0.13.0](https://codeload.github.com/MD-Anderson-Bioinformatics/NGCHM-R/zip/db0f9ff57800e8126dec95297b0006b8a15a069c) |
| `infercnvNGCHM.zip` | [Broad 0.1.1](https://codeload.github.com/broadinstitute/infercnvNGCHM/zip/944f2658516d8a695d28d6a18e2c579e3522e398) |
| `infercnv.tar.gz` | [Bioconductor inferCNV 1.14.2](https://bioconductor.org/packages/3.16/bioc/src/contrib/infercnv_1.14.2.tar.gz) |
| `ShaidyMapGen.jar` | [Official renderer](https://www.ngchm.net/Downloads/ShaidyMapGen.jar), SHA-256 `37478f0b66ae39c3bde6c1622e3aea1aa84c4b1a9f83b714caa3b5acae5a03d8`. This URL can change. Use the pinned build. |

From that directory, run the following in R. The tested installation omits two unused package imports from the local NGCHM installation metadata. The executable R source is unchanged. The renderer is supplied explicitly and the example data are unnecessary. The adapter loads the original inferCNV S4 class declaration and Broad heat map code directly.

```r
dir.create("Rlib")
lib <- normalizePath("Rlib", winslash="/")
.libPaths(c(lib,.libPaths()))
install.packages(c("tsvio","digest","httr","jsonlite","futile.logger","RColorBrewer"),
                 lib=lib,repos="https://cloud.r-project.org")
unzip("NGCHM.zip")
unzip("infercnvNGCHM.zip")
untar("infercnv.tar.gz",files="infercnv/R/inferCNV.R")
file.copy("infercnv/R/inferCNV.R",".")
broad <- "infercnvNGCHM-944f2658516d8a695d28d6a18e2c579e3522e398/R"
file.copy(file.path(broad,c("NextGenHeatMap.R","inferCNV_to_NGCHM.R")),".")
pkg <- "NGCHM-R-db0f9ff57800e8126dec95297b0006b8a15a069c"
desc <- file.path(pkg,"DESCRIPTION")
lines <- readLines(desc)
lines[lines=="    tsvio,"] <- "    tsvio"
writeLines(lines[!trimws(lines) %in% c("NGCHMSupportFiles,","NGCHMDemoData")],desc)
install.packages(pkg,lib=lib,repos=NULL,type="source")
```

## Independent comparison

Run the [verifier](ngchm/verify.py) with the prepared directory. It constructs synthetic fitted objects with two reference groups and two observation groups, calls the original software directly and compares every tile byte, axis and annotation plus the configuration excluding build time. It also checks missing input and a mismatched observation ID. The test covers map generation and archive contents. No patient data or viewer session was reproduced.

```sh
python -I -B docs/literature/ngchm/verify.py --java /path/to/java \
  --jar omicsmatic.jar --rscript /path/to/Rscript --source /path/to/runtime --out check.json
```
