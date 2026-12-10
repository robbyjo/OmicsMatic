#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla runtime_install.R NEW_LIBRARY 2.0.3 [DIRECTORY_OF_SOURCE_ARCHIVES]
main <- function(args) {
    if (length(args) < 2L || length(args) > 3L || !(args[2] %in% c("2.0.3", "2.0.4")))
        stop("Usage: Rscript --vanilla runtime_install.R NEW_LIBRARY 2.0.3|2.0.4 [SOURCE_ARCHIVE_DIRECTORY]")
    lib <- args[1]
    if (file.exists(lib)) stop("Select a new private library path")
    parent <- normalizePath(dirname(lib), mustWork = TRUE)
    target <- file.path(parent, basename(lib))
    stage <- tempfile(".mvmapit-install-", tmpdir = parent)
    dir.create(stage, mode = "0700")
    work <- tempfile("mvmapit-sources-")
    dir.create(work)
    on.exit(unlink(c(stage, work), recursive = TRUE), add = TRUE)
    .libPaths(c(stage, .libPaths()))
    Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = max(600, getOption("timeout")))
    if (.Platform$OS.type == "windows")
        message("Compiling these original sources on Windows requires Rtools appropriate to the installed R.")
    if (!requireNamespace("digest", quietly = TRUE)) {
        install.packages("digest", lib = stage)
        if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest for SHA-256 verification")
    }
    pins <- data.frame(name = c("RcppParallel", "RcppSpdlog", "FMStable", "harmonicmeanp", "truncnorm", "mvMAPIT"),
                       version = c("6.2.1", "0.0.29", "0.1-4", "3.0.1", "1.0-9", args[2]),
                       hash = c("6d076439020f64f502552ae924e93f62b6fefd2bb5c193987751dc7a48826ebc",
                                "a7687a8ab54dedc9642c16f7611360cc721ef8f170a26e4aa60a17f9650355e7",
                                "2a391061dc2d2e89f6639aada07e839fdf950c0b20e27566219bb89befb4e93a",
                                "2f5c58b2171955d79074ca15b2d3eee1eb41c26a19eb6b64220b46ca9c8a9d86",
                                "5156acc4d63243bf95326d6285b0ba3cdf710697d67c233a12ae56f3d87ec708",
                                if (args[2] == "2.0.3") "1028d173ec067a50a4157810b1040c1488cd0eedd699763403e826bebad564a9"
                                else "4d274312d24f7df6c45767c61345fd6471c48b44c4fbdeac27857e01102ab1ba"))
    get_archive <- function(i) {
        filename <- sprintf("%s_%s.tar.gz", pins$name[i], pins$version[i])
        if (length(args) == 3L) archive <- file.path(args[3], filename)
        else {
            archive <- file.path(work, filename)
            urls <- paste0("https://cloud.r-project.org/src/contrib/", c("", paste0("Archive/",pins$name[i],"/")), filename)
            for (url in urls) {
                ok <- try(utils::download.file(url, archive, mode = "wb", quiet = TRUE), silent = TRUE)
                if (identical(ok, 0L)) break
            }
        }
        if (!file.exists(archive) || digest::digest(file = archive, algo = "sha256") != pins$hash[i])
            stop("Missing or incorrect pinned archive ", filename, ". Restore it from ORIGINAL-REFERENCES.json.")
        normalizePath(archive)
    }
    # Obtain the release's real Imports, Depends and LinkingTo from the verified DESCRIPTION.
    package <- get_archive(nrow(pins))
    untar(package, files = "mvMAPIT/DESCRIPTION", exdir = work)
    desc <- read.dcf(file.path(work, "mvMAPIT", "DESCRIPTION"))
    deps <- unlist(strsplit(paste(desc[,intersect(colnames(desc), c("Imports","Depends","LinkingTo"))], collapse = ","), ","))
    required <- setdiff(trimws(sub("\\s*\\(.*", "", deps)), c("R",pins$name))
    missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) {
        if (length(args) == 3L) stop("Offline source restore also needs installed R dependencies: ", paste(missing, collapse=", "))
        install.packages(missing, lib = stage, dependencies = c("Depends","Imports","LinkingTo"))
    }
    actual <- character(nrow(pins))
    for (i in seq_len(nrow(pins))) {
        name <- pins$name[i]
        # Reuse exact already installed dependencies; always install the requested mvMAPIT package privately.
        installed <- try(as.character(utils::packageVersion(name)), silent = TRUE)
        if (name == "mvMAPIT" || !identical(installed, as.character(package_version(pins$version[i])))) {
            archive <- if (name == "mvMAPIT") package else get_archive(i)
            rc <- system2(file.path(R.home("bin"),"R"), c("CMD","INSTALL","-l",shQuote(stage),shQuote(archive)))
            if (rc != 0L) stop("Failed to build ", name, ". Inspect compiler output and R/C++/Fortran prerequisites.")
        }
        actual[i] <- as.character(utils::packageVersion(name, lib.loc = .libPaths()))
    }
    saveRDS(list(source_pins=pins, installed=actual, R=R.version.string), file.path(stage,"source-receipt.rds"))
    if (!file.rename(stage, target)) stop("Unable to publish completed private library")
    probe <- paste0(".libPaths(c(",encodeString(target, quote='"'),",.libPaths()));library(mvMAPIT);",
                    "stopifnot(as.character(packageVersion('mvMAPIT'))==",encodeString(args[2],quote='"'),")")
    rc <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla","-e",shQuote(probe)))
    if (rc != 0L) stop("Runtime failed final namespace probe; inspect ",target," and install again to a fresh library")
    cat("Verified mvMAPIT", args[2], "in", target, "\n")
}
main(commandArgs(trailingOnly = TRUE))
