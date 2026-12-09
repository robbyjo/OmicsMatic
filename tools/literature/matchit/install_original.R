#!/usr/bin/env Rscript
# Install into an explicitly selected R library. Upstream recommended/suggested packages are optional.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || length(args)>2L) stop("Usage: Rscript install_original.R LIBRARY [4.7.2|4.6.0|4.5.5]")
pins <- c("4.7.2"="f1b5ea251d1095c40afbd3c7d6af2922e2fd3c76885dfd4441459c4a158178ad",
          "4.6.0"="7a77c76db4b2f60aae1dcfeb805485c2355efc31f0cb128f8e5e1a8185aea815",
          "4.5.5"="ae39cafdd3a52487e3ebff1b49642f516cf64321fea90fa57ce3d545a259859e")
release <- if (length(args)==2L) args[2L] else "4.7.2"
if (!release %in% names(pins)) stop("Choose a supported release")
dir.create(args[1L],recursive=TRUE,showWarnings=FALSE)
lib <- normalizePath(args[1L],mustWork=TRUE)
.libPaths(c(lib,.libPaths()))
if (dir.exists(file.path(lib,"MatchIt"))) stop("Use a new library. The requested path already contains MatchIt")
archive <- tempfile(fileext=".tar.gz")
tryCatch({
    url <- sprintf("https://cran.r-project.org/src/contrib/Archive/MatchIt/MatchIt_%s.tar.gz",release)
    utils::download.file(url,archive,mode="wb",quiet=TRUE)
    if (!nzchar(Sys.which("sha256sum"))) stop("Install sha256sum to verify the upstream archive")
    checksum <- strsplit(system2("sha256sum",shQuote(archive),stdout=TRUE)," ",fixed=TRUE)[[1L]][1L]
    if (!identical(checksum,unname(pins[release]))) stop("Archive SHA-256 differs")
    needed <- c("backports","chk","rlang","Rcpp","RcppProgress")
    missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
    if (length(missing)) utils::install.packages(missing,lib=lib,repos="https://cloud.r-project.org")
    utils::install.packages(archive,lib=lib,repos=NULL,type="source")
    path <- find.package("MatchIt",lib.loc=lib)
    stopifnot(as.character(utils::packageVersion("MatchIt",lib.loc=lib))==release)
    cat("Installed MatchIt",release,"in",path,"\n")
},finally=unlink(archive))
