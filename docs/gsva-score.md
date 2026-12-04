# Gene set variation analysis with Bioconductor GSVA

`gsva-score` runs the original R package on a prepared bulk expression matrix. It supports the `gsva(expr, groups)` interface from GSVA 1.40.1 and the `gsva(gsvaParam(expr, groups))` interface from 2.6.15. Select the package and kernel used in your source analysis. [Historical source](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.13/bioc/src/contrib/GSVA_1.40.1.tar.gz) · [Modern source](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.23/bioc/src/contrib/GSVA_2.6.15.tar.gz)

```sh
java -jar omicsmatic.jar gsva-score \
  --edition 1.40.1 --kernel Poisson --input-class summarized-experiment \
  --min-size 10 --max-size 6000 \
  --matrix normalized-expression.tsv.gz --gene-sets pathways.gmt --out gsva-scores
```

Use one sample per row. The matrix header starts with `sample_id`, followed by the measured gene identifiers. Supply finite numeric expression on the scale used by the study. The command accepts plain or gzip-compressed TSV and constructs a single assay named `counts` for `summarized-experiment`. Preserve the complete measured feature background. Each GMT row contains a unique set name, description and gene identifiers, separated by tabs. Identifiers are matched as supplied.

For a modern double-precision matrix, use `--edition 2.6.15 --input-class matrix --kernel auto`. The modern package chooses its estimator using the assay storage and sample count. The default assay storage is `double`. Use `--storage integer` when the source assay was an R integer matrix. The historical package defaults to Gaussian, and accepts Gaussian, Poisson or direct empirical CDFs (`none`). Both versions default to a minimum set size of one and an unlimited maximum. The command uses the package’s unmodified GSVA ranking and score defaults with serial execution.

## Results and warnings

- **Scores** are in `results/scores.tsv`, with one row per input sample and one column per set returned by GSVA. The R bridge writes 17 significant digits.
- **Coverage** is in `results/coverage.tsv`. It distinguishes genes present in the supplied matrix from the sets GSVA actually scored after its feature and size filters. `results/unmatched.tsv` lists members absent from the input. Repeated GMT members reach the selected upstream version.
- **Warnings** appear in `WARNINGS.md` and the terminal. Inspect this file along with `gsva.log` for discarded constant features, absent genes and nonfinite scores. `results/runtime.json` records the actual package versions, input storage, scoring options and axis sizes. The outer manifest records file hashes and the modern package’s ECDF decision when reported.
- **Exit 3** means the selected R interpreter, package version or required R library is unavailable. Select the correct R installation and private package library, then rerun in a new directory. **Exit 2** records invalid input, an unsupported option or an upstream calculation failure. Read the original diagnostic in `WARNINGS.md` and `gsva.log`, correct the issue, and choose a new output directory. Failed and skipped runs publish no score table.

## Runtime selection

The command looks for `~/.local/opt/omicsmatic/gsva/<edition>/bin/Rscript` and otherwise uses `Rscript` on the executable search path. You can select any compatible installation explicitly with `--rscript /path/to/Rscript --r-library /path/to/library`. Check that it can load GSVA at exactly the requested version, SummarizedExperiment, BiocParallel and jsonlite. The validated historical installation uses R 4.1.3, GSVA 1.40.1, SummarizedExperiment 1.22.0 and DESeq2 1.32.0. The modern package was tested with R 4.6.2. [Runtime versions and recovery](literature/gsva/RUNTIMES.json)
