# Original scDist 1.1.5

`scdist fit-original` runs the tagged R function on a normalized gene-by-cell matrix. P046 used scDist 1.1.5 to compare transcriptional conditions within human cell classes. The authors supplied fixed condition and batch effects and a random intercept for the sample. Select the appropriate normalized assay and cell subset before fitting. [P046 Methods](https://www.nature.com/articles/s41586-026-10987-6) · [Original MIT-licensed release](https://github.com/phillipnicol/scDist/tree/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84)

## Install or select R

Select a personal installation with `--rscript` and `--r-library`, or `SCDIST_RSCRIPT` and `SCDIST_R_LIBRARY`. The following command installs the release in a new private directory. It requires the R dependencies listed in its DESCRIPTION to be visible in the chosen R installation. The installer verifies the original archive and loads the installed package in a fresh R process.

```sh
python3 tools/literature/scdist/runtime_install.py --download --prefix ./scdist-1.1.5
```

The qualified Ubuntu 24.04/R 4.6 supplement includes 56 frozen upstream archives. It extends the host R installation, which supplies packages including Matrix, lmerTest and lme4. Source archives require the appropriate compilers, R headers and system development libraries. An existing compatible shared library can also be supplied via `R_LIBS`. [Generation-specific sources, sizes, digests and restore commands](ORIGINAL-REFERENCES.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/scdist/1.1.5/scDist-1.1.5.tar.gz#1796932672571612' .
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/scdist/1.1.5/r4.6-noble-support.zip#1796932673910970' .
python3 tools/literature/scdist/runtime_install.py --archive scDist-1.1.5.tar.gz \
  --dependency-bundle r4.6-noble-support.zip --prefix ./scdist-ubuntu --jobs 2
```

## Fit a cell-matched model

```sh
java -jar omicsmatic.jar scdist fit-original --expression-rds normalized.rds \
  --metadata cells.tsv --condition condition --reference control --clusters cell_class \
  --covariates batch --categorical batch --random-effects donor --pcs 20 --min-cells 20 \
  --seed 1 --export-loadings true --r-library ./scdist-1.1.5/lib --out fit
```

Use a trusted RDS containing a numeric matrix or a double sparse Matrix with unique gene and cell dimnames. A normalized TSV may be supplied with `--expression`. Its first column is `gene` and remaining headers are cell IDs. The metadata TSV starts with `cell` and can be in any row order. Expression and metadata must contain the same cells. The upstream release converts the sparse input to a dense double matrix. For 36,602 genes and 29,379 cells, one dense copy requires about 8.0 GiB, in addition to transposition, per-cluster computations and retained scores.

`design.tsv` records metadata aliases, roles, covariate types and factor references. Text covariates become factors. Numeric covariates are continuous unless named in `--categorical`. `--condition-type numeric` estimates a one-unit slope. The original function always extracts the second fitted coefficient for a categorical condition. With three or more levels, check its reference and the levels sampled per cluster. Optional `--weights` accepts a two-column TSV headed `gene` and `weight` with finite nonnegative weights for every expression gene. The original applies the square roots of these weights to the PCA loadings before computing the cell scores.

`results.tsv` reports the original posterior median Euclidean distance, its 95% posterior interval, summed and maximum-statistic Monte Carlo P values, squared-distance estimate, standard error and summed Wald statistic. `--truncate true` truncates negative squared-distance estimates at zero. `cluster-status.tsv` accounts for fitted and skipped clusters. `components.tsv` reports signed PC coefficients, standard errors and degrees of freedom. `genes.tsv` records the signed reconstructed gene effects. `--export-loadings true` adds gene-by-PC loadings. `fit.rds` includes the complete original model, including per-cell metadata and expression-derived scores. Treat it as study data.

Without random effects, the source uses linear models. With random intercepts, it fits REML mixed models. It estimates the posterior distance using 10,000 ASH draws and computes its P values using 100,000 draws from component F distributions. The default seed is 1. The bridge sets the R RNG and one BLAS/OpenMP thread. `settings.tsv` records actual R and dependency versions. [Original fitting algorithm](https://github.com/phillipnicol/scDist/blob/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84/R/scDist.R)

## Compare conditions and cell types

`scdist compare-original` accepts the same normalized matrix, metadata and design. It runs the original release’s internal `condition_v_celltype_distance` with tidyverse and yields `cell-type-distances.tsv`, `condition-distances.tsv`, `comparison-status.tsv` and `comparison.rds`. Between-cell-type fits use the inner function’s own settings. Failed pairs can appear as exact zero distances. Inspect the pair status and original log before interpreting a zero. [Original comparison method](https://github.com/phillipnicol/scDist/blob/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84/R/condition_v_celltype_distance.R)

## Diagnose a run

Exit 3 and `WARNINGS.md` identify an unavailable R executable, missing required package or wrong scDist release. Restore or select the specified libraries and rerun in a new output directory. Exit 2 identifies invalid data or options, a source modeling error or a timeout. Check `original.log`, gene/cell IDs, observed factor levels, model rank, and the PC count relative to genes and eligible cells. For successful runs, `cluster-status.tsv` and `source-warnings.txt` (when produced) describe partial fits and original warnings.
