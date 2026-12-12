# Cluster a cell matrix with the original Rphenograph package

P040 used Rphenograph for unsupervised clustering of FastMNN-corrected imaging mass cytometry data. The input to this command is a prepared matrix with one cell per row. Supply the corrected coordinates or the chosen transformed features in their analysis order. The command invokes the original R function with the requested `k` and R random seed. [P040 methods](https://doi.org/10.1038/s41586-026-10954-1) · [Pinned R implementation](https://github.com/JinmiaoChenLab/Rphenograph/blob/0298487f0ee13aac55eb77d19992f6bd878ba2fc/R/phenograph.R)

**Reported release unresolved.** P040 names Rphenograph 0.1.1 with `k=40`. All four commits in the previously audited original Rphenograph source history declare 0.99.1. The CRAN package robustSingleCell 0.1.1 contains matching method code, but its use by the study is unconfirmed. This CLI qualifies the identifiable Rphenograph 0.99.1 release. The earlier standalone workflow also supports its frozen R 4.3.3 environment and detailed coefficient-event audit. [Original source review](../PHENOGRAPH_SOURCE_REVIEW.md) · [Standalone workflow](../RPHENOGRAPH099_WORKFLOW_DEVELOPMENT.md)

## Run

The first column of the tab-separated input contains unique, nonempty cell identifiers. Each subsequent column contains one finite numerical feature. Plain and gzip-compressed TSV files are supported. Use a header row with distinct, nonempty column names. IDs and column names may contain spaces. The output directory must be new.

```sh
java -jar omicsmatic.jar rphenograph cluster-original \
  --input corrected-cells.tsv --k 40 --seed 1 \
  --rscript Rscript --r-library /analysis/R-library --out p040-clustering
```

The default `k` is 30 and the default seed is 1. The spreadsheet row order matters because the package identifies cells by their row positions. The installed igraph version and RNG state can affect the Louvain partition. The study guide reports which historical settings and assignments were available. [Study evidence](P040.md) · [Upstream graph clustering documentation](https://r.igraph.org/reference/cluster_louvain.html)

| Output | Contents |
| --- | --- |
| `membership.tsv` | One row per input cell, with its original cluster number. A cell absent from the graph has cluster `NA`. |
| `edges.tsv` | Endpoints and half-Jaccard weight for each original undirected edge, including parallel edges and self-loops. Each row follows the original edge sequence. |
| `neighbors.tsv` | The post-trimming RANN neighbor list per cell, with one-based ranks. The original package drops the first returned column. Distance ties can leave the query cell among the retained neighbors. |
| `model.rds` | The graph and communities objects returned by the original function. Use the recorded R package versions to read the objects. |
| `summary.tsv` | Numbers of cells, graph vertices, edges, communities and omitted cells, modularity, parameters and package versions. |

For large data, add `--tables membership`. The complete original graph and partition remain in `model.rds`. The membership and summary tables are written without the additional nearest-neighbor query or the two large text exports. The original algorithm still requires memory for the full neighbor matrix, candidate edge weights and igraph object. Runtime logs and recorded warnings accompany each successful analysis. [Original graph construction](https://github.com/JinmiaoChenLab/Rphenograph/blob/0298487f0ee13aac55eb77d19992f6bd878ba2fc/src/jaccard_coeff.cpp)

## Install the upstream packages

Use R with a C++ compiler and the R development headers for source installation. The tested Linux base provided R 4.6.2, igraph 2.3.1, Rcpp 1.1.1.1.1 and ggplot2 4.0.3. Starting from an R installation with these dependencies, the helper verifies archive SHA-256 digests and installs RANN 2.6.2 and Rphenograph 0.99.1 into a new private library. If the dependencies live in another private R library, include it in `R_LIBS` for setup and execution.

```sh
python3 tools/literature/rphenograph_setup.py --out /analysis/R-library
R_LIBS_USER=/analysis/R-library Rscript --vanilla -e \
  'invisible(loadNamespace("Rcpp")); print(packageVersion("Rphenograph"))'
```

The installer pins the Rphenograph Git commit and the RANN archive version. The adapter records the installed dependency versions for every successful run. Direct invocations should load the Rcpp namespace before calling the unmodified Rphenograph function, which needs Rcpp's compiled RNG registration. [Rphenograph source](https://github.com/JinmiaoChenLab/Rphenograph/tree/0298487f0ee13aac55eb77d19992f6bd878ba2fc) · [RANN source archive](https://cran.r-project.org/src/contrib/Archive/RANN/RANN_2.6.2.tar.gz)

**Exit 3 — analysis skipped.** Supply the missing matrix, Rscript or private package library identified in `WARNINGS.md`. With restricted installation permissions, use an existing authorized installation. **Exit 2 — analysis failed.** Correct the cause in `WARNINGS.md`, then retry in a new output directory. Check identifier uniqueness, finite features, available memory and the requested neighbor count. The source requires `k <= number of cells − 2`. In the tested release, `k=1` drops a matrix dimension and the original function errors. Use `k >= 2` for a valid matrix input to its Jaccard calculation. A graph with zero vertices or edges, or a partition with nonfinite modularity, yields exit 2. The warning reports the original vertex count, edge count and modularity.

## Verified comparisons

The published iris example contained 149 distinct rows. Its 6,705 edges formed three communities at seed 1 and `k=45`. The two additional cases exercised tied cells, repeated edges, self-loops, omitted vertices and membership-only export. Every exported neighbor rank and cluster label matched direct R execution. Nine error and skip controls checked the diagnostic and absence of a reported clustering. [Original comparisons](ORIGINAL-VALIDATION.json) · [Native Java command](NATIVE.md) · [Independent validator](../../../tools/literature/rphenograph_original_validate.py)
