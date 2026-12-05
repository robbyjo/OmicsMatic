# Standard RCTD 2.2.1 runtime

P117 reports spacexr 2.2.1. The archived adrenal code includes 18 calls that pass `run.RCTD` as a function to the hierarchical doublet analyses. Four inspected notebooks contain no installation revision, and the archive contains no R environment lockfile. The qualified runtime uses the last upstream commit preceding the May 2026 code deposit, `9f5dc33c8060f946c6072a138b70e189636e1435`. The December 2026 revision with the same package version retains the ordinary RCTD source and example data and changes four C-SIDE and replicate-analysis files. [Study code deposit](https://doi.org/10.5281/zenodo.20258071) · [Selected source](https://github.com/dmcable/spacexr/tree/9f5dc33c8060f946c6072a138b70e189636e1435) · [Runtime and comparison details](RUNTIMES.json)

The authorized Linux host has a private R 4.6.2 wrapper at `~/.local/opt/omicsmatic/spacexr/2.2.1/bin/Rscript`. It selects a dedicated R package library. The runtime receipt lists loaded dependency versions, ten added CRAN source archives and their SHA-256 hashes. To restore the package on a compatible host, install the required R package dependencies into a private library. Verify the additional source archives against the receipt and install the pinned source with `R CMD INSTALL -l "$R_LIBS_USER" <spacexr-checkout>`. The CRAN source archive preserves superseded dependency releases. [Package dependencies](https://github.com/dmcable/spacexr/blob/9f5dc33c8060f946c6072a138b70e189636e1435/DESCRIPTION) · [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/)

## Original public control

The complete upstream cerebellum example pairs 475 single nuclei across 19 reference categories with 100 Slide-seq spots. With the original selection defaults, 71 spots entered both fits. Doublet mode returned 43 singlets, 11 certain doublets, 10 uncertain doublets and 7 rejected spots. The original full mode returned a weight for each of the 19 categories at every eligible spot. These are the standard controls. The modified P055 mouse brain solver and the P117 adrenal study have separate evidence. [Numerical results and output hashes](RUNTIMES.json) · [Fixed generations for all four original inputs](VIGNETTE-REFERENCE-GCS.json)

**Both original runs warned about the supplied reference UMI totals.** All 475 reference cells have metadata totals 503 to 18,696 counts higher than their sums over the provided genes. The authors’ vignette passes those metadata totals to the constructor. Both controls retained them. When using a different dataset, check that its cell totals use the intended gene set before interpreting the fit.

From the repository root, run the two original fits as follows. The output directories should be new and writable. The runner writes the raw RCTD weight matrices, the doublet classifications and a checksum summary.

```sh
r="$HOME/.local/opt/omicsmatic/spacexr/2.2.1/bin/Rscript"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$r" --vanilla tools/literature/rctd/check_runtime.R full /tmp/rctd-control-full
"$r" --vanilla tools/literature/rctd/check_runtime.R doublet /tmp/rctd-control-doublet
```

**If spacexr cannot load, skip the model fit.** Check `"$r" --vanilla -e 'library(spacexr); print(packageVersion("spacexr"))'` and address the reported package or R library path before retrying. A missing cell classification can also be an intended original result. In doublet mode, read the `spot_class` field to distinguish `reject` from confident assignments.
