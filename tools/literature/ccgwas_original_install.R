# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla tools/literature/ccgwas_original_install.R PRIVATE_LIBRARY
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || !nzchar(args[[1L]])) stop("Supply one private R library directory")
dir.create(args[[1L]], recursive=TRUE, showWarnings=FALSE)
lib <- normalizePath(args[[1L]], mustWork=TRUE)
.libPaths(c(lib, .libPaths()))
options(repos=c(CRAN="https://cloud.r-project.org"))
packages <- c("remotes", "data.table", "R.utils")
needed <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(needed)) install.packages(needed, lib=lib)
if (!all(vapply(packages, requireNamespace, logical(1), quietly=TRUE))) {
    stop("Install remotes, data.table and R.utils for this R version and retry")
}
sha <- "ce9764da946189623a0164f156ad119773bc32f5"
desc <- if (file.exists(file.path(lib, "CCGWAS", "DESCRIPTION"))) packageDescription("CCGWAS", lib.loc=lib)
if (is.null(desc)) {
    remotes::install_github(paste0("wouterpeyrot/CCGWAS@",sha), lib=lib,
                            dependencies=FALSE, upgrade="never", build_vignettes=FALSE)
}
desc <- packageDescription("CCGWAS", lib.loc=lib)
if (!identical(desc$Version,"0.1.0") || !identical(desc$RemoteSha,sha)) {
    stop("The private library contains a different CC-GWAS source. Choose a fresh private library.")
}
cat("Verified CCGWAS ",desc$Version," at ",desc$RemoteSha," in ",lib,"\n",sep="")
