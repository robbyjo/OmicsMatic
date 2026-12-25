#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent checks using the installed R package. Never source the downloaded analysis scripts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Use reference.R STUDY NEW")
study <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
pkgs <- c("Rcpp", "RcppParallel", "parallelDist", "vegan", "permute")
if (!all(vapply(pkgs, requireNamespace, logical(1L), quietly = TRUE))) {
    message("SKIP3. Install working parallelDist and vegan libraries with dependencies for this Rscript.")
    quit(status = 3L)
}
library(parallelDist)
library(vegan)
stopifnot(!file.exists(out), dir.create(out), file.exists(file.path(study, "study.json")))
options(digits = 17, OutDec = ".", warn = 1)
write.tab <- function(name, d) {
    write.table(d, file.path(out, paste0(name, ".tsv")), sep = "\t", row.names = FALSE,
                col.names = TRUE, quote = FALSE, na = "NA")
}
write.tab("versions", data.frame(package = c("R", pkgs), version = c(as.character(getRversion()),
    vapply(pkgs, function(p) as.character(packageVersion(p)), character(1)))))
write.input <- function(name, x) {
    if (is.null(rownames(x))) rownames(x) <- paste0("r", seq_len(nrow(x)))
    if (is.null(colnames(x))) colnames(x) <- paste0("v", seq_len(ncol(x)))
    write.tab(name, data.frame(id = rownames(x), x, check.names = FALSE))
    x
}
read.wide <- function(name) {
    # Reading transposed studies as one numeric row at a time avoids 30,000 R data-frame columns.
    lines <- readLines(file.path(study, paste0(name, ".tsv")))
    header <- strsplit(lines[[1]], "\t", fixed = TRUE)[[1]]
    cells <- strsplit(lines[-1], "\t", fixed = TRUE)
    x <- do.call(rbind, lapply(cells, function(row) as.numeric(row[-1])))
    rownames(x) <- vapply(cells, "[", character(1), 1L)
    colnames(x) <- header[-1]
    stopifnot(all(is.finite(x)))
    x
}
# Store the lower triangle in dist order including identifiers and nonfinite classifications.
cases <- NULL
control <- function(name, x, method, input, options = "-", ...) {
    d <- parDist(x, method = method, threads = 1L, ...)
    ij <- which(lower.tri(matrix(0, nrow(x), nrow(x))), arr.ind = TRUE)
    stopifnot(identical(attr(d, "Labels"), rownames(x)), length(d) == nrow(ij))
    write.tab(paste0("expected-", name), data.frame(row = rownames(x)[ij[,1]],
        column = rownames(x)[ij[,2]], distance = sprintf("%.17g", as.numeric(d))))
    cases <<- rbind(cases, data.frame(name, input, method, options, pairs = length(d)))
}
methods <- c("bhjattacharyya", "bray", "canberra", "chord", "divergence", "dtw",
             "euclidean", "fJaccard", "geodesic", "hellinger", "kullback", "mahalanobis",
             "manhattan", "maximum", "minkowski", "podani", "soergel", "wave",
             "whittaker", "binary", "braun-blanquet", "dice", "fager", "faith",
             "hamman", "kulczynski1", "kulczynski2", "michael", "mountford", "mozley",
             "ochiai", "phi", "russel", "simple matching", "simpson", "stiles",
             "tanimoto", "yule", "yule2", "cosine", "hamming")
stopifnot(length(methods) == 41)
set.seed(141)
x <- write.input("continuous", matrix(sample.int(100L, 88L, replace = TRUE), nrow = 11))
bits <- write.input("bits", matrix(sample(0:1, 12L*141L, replace = TRUE), nrow = 12L))
for (method in methods) {
    use.bits <- match(method, methods) %in% 20:39
    control(gsub(" ", "-", method), if (use.bits) bits else x, method, if (use.bits) "bits" else "continuous")
}
for (p in c(0.5, 1.75, 3)) {
    control(paste0("p", p), x, "minkowski", "continuous", paste("--p", p), p = p)
}
s <- diag(8L) + 1
dimnames(s) <- list(colnames(x), colnames(x))
invisible(write.input("cov", s))
invisible(write.input("precision", solve(s)))
control("covariance", x, "mahalanobis", "continuous", "--cov cov.tsv", cov = s)
control("precision", x, "mahalanobis", "continuous", "--cov precision.tsv --inverted true",
        cov = solve(s), inverted = TRUE)
edge <- write.input("edge", rbind(c(0,0,0,0), c(0,0,0,0), c(1,0,3,0), c(-1,0,3,0),
                                  c(0,2,0,0), c(1,0,3,0)))
for (method in setdiff(methods, c("mahalanobis","dtw"))) {
    control(paste0("edge-", gsub(" ", "-", method)), edge, method, "edge")
}
time <- write.input("series", matrix(sample(0:7, 11L*17L, replace = TRUE), nrow = 11L))
patterns <- c("symmetric1","symmetric2","symmetricP0","symmetricP05","symmetricP1","symmetricP2",
              "asymmetric","asymmetricP0","asymmetricP05","asymmetricP1","asymmetricP2")
for (step in patterns) {
    for (norm in c("none", "n", "n+m", "path.length")) {
        # P05 has five transitions. The upstream traceback handles only three.
        if (norm == "path.length" && endsWith(step, "P05")) next
        control(paste0(step, "-", norm), time, "dtw", "series",
                paste("--step-pattern", step, "--normalize", norm),
                step.pattern = step, norm.method = norm)
    }
    control(paste0(step, "-band"), time, "dtw", "series",
            paste("--step-pattern", step, "--band 2"), step.pattern = step, window.size = 2L)
}
# P156. Generated values test the published endpoint convention and missing-value denominator.
z <- matrix(sample(c(0L,1L,NA_integer_), 18L*96L, replace = TRUE), nrow = 18L)
z <- write.input("positions", z)
smooth <- sapply(seq_len(ncol(z)-40L), function(i) rowMeans(z[,i:(i+39L),drop=FALSE], na.rm=TRUE))
stopifnot(ncol(smooth) == 56L, all(is.finite(smooth)))
control("P156", smooth, "euclidean", "positions", "--window-size 40")
genus <- read.wide("genus")
stopifnot(nrow(genus) == 101L, all(rowSums(genus) > 0))
control("P054-genus", decostand(genus, "hellinger"), "bray", "@genus", "--transform hellinger")
counts <- read.wide("counts")
stopifnot(nrow(counts) == 363L, min(rowSums(counts)) == 6235L)
set.seed(123)
rare <- rrarefy(counts, sample = 6235L)
rare <- rare[, colSums(rare) != 0, drop=FALSE]
stopifnot(all(rowSums(rare) == 6235L))
cat("Reconstructed sample-by-feature dimensions", dim(rare), "\n")
rare <- write.input("community", rare)
control("P054-community", rare, "binary", "community")
write.tab("dimensions", data.frame(dataset=c("genus","community","smoothed"),
    rows=c(nrow(genus),nrow(rare),nrow(smooth)), columns=c(ncol(genus),ncol(rare),ncol(smooth))))
write.tab("cases", cases)
cat("PASS.", nrow(cases), "reference comparisons. Review the study limitations.\n")
