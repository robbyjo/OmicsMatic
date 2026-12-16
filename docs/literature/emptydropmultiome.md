# EmptyDropsMultiome paired droplet calls

[The human skeletal atlas (R021), Data preprocessing](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/)
repeated barcode calling by comparing paired RNA and ATAC counts with background in each assay.
Its label is EmptyDropMultiome v1.0.0. The [cited method](https://doi.org/10.1186/s13059-024-03259-x)
and [public R package](https://github.com/MarioniLab/EmptyDropsMultiome/tree/a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd)
spell the name EmptyDropsMultiome.

**Version warning.** The public `first_release` tag declares [0.0.0.9000](https://github.com/MarioniLab/EmptyDropsMultiome/blob/a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd/DESCRIPTION).
The adapter runs that source with automatic threshold fitting. The paper's exact build,
cutoff and individual droplet calls remain unverified. Cell Ranger execution is excluded.

## Prerequisites

Use a local R library with the following dependencies. Install only where permitted.

```r
install.packages(c("BiocManager", "ggplot2", "mixtools", "Matrix"))
BiocManager::install(c("DropletUtils", "S4Vectors"), ask=FALSE, update=FALSE)
download.file("https://codeload.github.com/MarioniLab/EmptyDropsMultiome/tar.gz/a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd",
              "upstream.tar.gz", mode="wb")
```

Use this exact archive. The adapter verifies its SHA-256
`77b280ec9ca88fe684de7311d912f506085aa0621020c4678adab7732e62b672`
before loading the original R functions. Set `R_LIBS_USER` to the installed dependency
library when using a private location. The run uses `Rscript --vanilla` and needs no network access.

## Call one library

```sh
java -jar omicsmatic.jar emptydropmultiome call --rna rna.tsv.gz --atac atac.tsv.gz \
  --source-file upstream.tar.gz --rscript /path/to/Rscript --out new-calls
```

Use two unfiltered count matrices from the same library in sparse long form.
Each TSV starts with the following three columns. Here tabs separate values.

```text
barcode	feature	count
B1	geneA	2
B1	geneB	3
B2	geneA	0
```

Provide enough droplets to estimate the ambient component. The example illustrates format only.
Include the same barcode set in both files. Group each barcode's rows together, with each
feature at most once per barcode. Barcodes may use ASCII letters, digits, dots, underscores,
pluses, colons and hyphens. Use distinct feature identifiers per matrix and nonnegative integer
counts. Omitted entries are zero. Supply an explicit zero for an all-zero barcode.
The adapter preserves first appearance order for features and columns in each matrix.
The upstream merge uses barcode names. Preserve input order and software versions to reproduce
a stochastic run.

## Results and required actions

- `calls.tsv` gives the final score and a call for **every** barcode. The rule is
  `FDR_multi < --fdr`, default 0.001 following the [package vignette](https://github.com/MarioniLab/EmptyDropsMultiome/blob/a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd/README.md).
- `droplets.tsv` preserves all 17 upstream statistics for each barcode, including `NA`.
  The package combines available paired P values by arithmetic mean, applies BH and
  filters low-count barcodes. It sets the final score to zero above the upper line.
  Review `above_ambiguous` and the pre-override `FDR` when interpreting such calls.
- `thresholds.tsv` records both ambient fits and the decision lines. Inspect these
  and `provider.log` for fit problems. `versions.tsv` and `manifest.yaml` capture
  packages, inputs and parameters. Default `--seed 42` also seeds mixture fitting.
- **Monte Carlo warning.** Inspect `Limited_RNA` and `Limited_chromatin`. Increase
  `--niter-rna` (default 10000) or `--niter-atac` (25000) near the decision boundary.
- **SKIP3.** Restore the missing input, archive, Rscript executable or R packages.
  If installation is unavailable, leave this analysis skipped.
- **FAIL2.** Check `WARNINGS.md`, the archive checksum, barcode pairing, integer counts
  and availability of unfiltered background droplets. For timeouts increase `--timeout`
  in seconds (default 3600). Always retry with a fresh output directory. Failed and
  skipped analyses produce no calls.

## Independent upstream check

Install the same source as an R package into the private library for verification only,
using `install.packages("upstream.tar.gz", repos=NULL, type="source")`. Then run
[the Python verifier](emptydropmultiome/verify.py) with Python 3.11 or later.

```sh
python docs/literature/emptydropmultiome/verify.py --java /path/to/java --jar omicsmatic.jar \
  --rscript /path/to/Rscript --source-file upstream.tar.gz --work fresh-check --receipt new-check.json
```

[The independent R call](emptydropmultiome/reference.R) uses synthetic paired matrices
in memory with the ATAC columns reversed. It exports the same counts for the adapter.
The verifier checks all 550 barcode identities, all 17 numeric or missing fields per
barcode, eight fit parameters, final decisions and missing-source behavior. Numeric
tolerances are 1e-12 relative and 1e-13 absolute. The fixture deliberately uses 512
iterations per assay, seed 872 and a 0.05 cutoff to exercise both the statistical and
upper-line decisions. These are test settings.

With R 4.6.1, DropletUtils 1.32.1, Matrix 1.7.5, ggplot2 4.0.5, mixtools 2.0.0.1
and S4Vectors 0.50.3, the independent run and adapter agreed on 51 positive calls.
Of these, 40 were above the upper line. In total, 125 droplets reached a Monte Carlo limit.
