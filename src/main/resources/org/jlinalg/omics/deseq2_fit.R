# SPDX-License-Identifier: GPL-3.0-or-later
# Numeric-only worker for DESeq2 1.52.0. No user-supplied labels, formulas or R objects.
options(warn = 1, OutDec = ".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Expected MODE DIR MINMU NORMALIZATION RETENTION")
mode <- args[[1L]]
directory <- args[[2L]]
minmu <- as.numeric(args[[3L]])
trends <- c("parametric", "mean", "local")
if (!mode %in% c("retry", "refit", trends)) stop("Unknown DESeq2 fit mode")
if (!dir.exists(directory)) stop("Missing DESeq2 work directory")
if (!is.finite(minmu) || minmu <= 0) stop("MINMU must be finite and positive")
unavailable <- function(reason) {
    message(reason)
    quit(save = "no", status = 3L)
}
if (!requireNamespace("DESeq2", quietly = TRUE))
    unavailable("DESeq2 1.52.0 could not load. Supply the original package and dependencies in the R library path.")
version <- as.character(getNamespaceVersion("DESeq2"))
if (version != "1.52.0") unavailable(paste("Expected DESeq2 1.52.0, found", version))

read_matrix <- function(name) {
    x <- as.matrix(utils::read.table(file.path(directory, name), header = FALSE,
        sep = "\t", quote = "", comment.char = "", row.names = NULL, colClasses = "numeric",
        fill = FALSE, blank.lines.skip = FALSE, check.names = FALSE))
    if (!length(x) || any(!is.finite(x))) stop("Expected finite numeric values in ", name)
    x
}

X <- read_matrix("design.tsv")
y <- read_matrix("counts.tsv")
nf <- read_matrix("factors.tsv")
genes <- nrow(y)
samples <- ncol(y)
terms <- ncol(X)
if (nrow(X) != samples || !identical(dim(nf), dim(y)))
    stop("Counts, factors and model matrix dimensions disagree")
if (any(y < 0 | y > .Machine$integer.max | y != trunc(y)))
    stop("Counts must be nonnegative R integers")
if (any(nf <= 0)) stop("Normalization factors must be positive")
storage.mode(y) <- "integer"
zero <- rowSums(y) == 0
index <- seq_len(genes)
dimnames(y) <- list(paste0("g", index), paste0("s", seq_len(samples)))
dimnames(X) <- list(colnames(y), paste0("x", seq_len(terms)))
cd <- data.frame(index = seq_len(samples), row.names = colnames(y))
dds <- DESeq2::DESeqDataSetFromMatrix(countData = y, colData = cd, design = X)
# A repeated matrix and a vector can follow different dispersion code paths.
# Preserve the declared representation even when all factor rows are equal.
if (args[[4L]] == "sample") {
    if (any(nf != rep(nf[1L, ], each = genes))) stop("Inconsistent sample factors")
    DESeq2::sizeFactors(dds) <- nf[1L, ]
} else if (args[[4L]] == "matrix") {
    DESeq2::normalizationFactors(dds) <- nf
} else stop("Unknown normalization mode")

if (mode == "retry") {
    alpha <- read_matrix("dispersion.tsv")
    if (nrow(alpha) != genes || ncol(alpha) != 1L || any(alpha <= 0))
        stop("Supply one positive dispersion per retry row")
    if (any(zero)) stop("Omit all-zero rows before requesting a coefficient retry")
    DESeq2::dispersions(dds) <- alpha[, 1L]
    # Same call as nbinomWaldTest with betaPrior=FALSE and a supplied matrix.
    # The original code decides which rows need optim. Preserve its iterations,
    # C++ leverages and final likelihood even when optim replaces coefficients.
    fit <- DESeq2:::fitNbinomGLMs(object = dds, modelMatrix = X, renameCols = FALSE,
        useQR = TRUE, useOptim = TRUE, minmu = minmu)
    if (length(fit$betaConv) != genes || !isTRUE(all(fit$betaConv)))
        stop("DESeq2 did not converge for every retry row. Inspect the input rows and model.")
    if (length(fit$betaIter) != genes || length(fit$logLike) != genes ||
        !identical(dim(fit$betaMatrix), c(genes, terms)) ||
        !identical(dim(fit$betaSE), c(genes, terms)) ||
        !identical(dim(fit$mu), dim(y)) || !identical(dim(fit$hat_diagonals), dim(y)))
        stop("Unexpected dimensions in DESeq2 retry results")
    response <- cbind(index, fit$betaIter, fit$logLike, fit$betaMatrix, fit$betaSE,
                      fit$mu, fit$hat_diagonals)
    tol <- sqrt(.Machine$double.eps)
    if (any(!is.finite(response)) || any(fit$betaIter < 1 | fit$betaIter != trunc(fit$betaIter)) ||
        any(fit$betaSE <= 0) || any(fit$mu <= 0) || any(fit$logLike > tol) ||
        any(fit$hat_diagonals < -tol | fit$hat_diagonals > 1 + tol))
        stop("DESeq2 returned invalid or nonfinite retry results")
    actual <- "retry"
} else {
    trend.path <- file.path(directory, "trend.rds")
    if (mode == "refit") {
        if (any(zero)) stop("Omit newly zero rows before refitting")
        # The launcher moves only this run's own pinned trend into this private directory.
        fn <- readRDS(trend.path)
        prior <- attr(fn, "dispPriorVar", exact = TRUE)
        if (!is.function(fn) || length(prior) != 1L || !is.finite(prior) || prior <= 0)
            stop("Missing original fitted dispersion function or prior variance")
        # refitWithoutOutliers reuses the family trend, including varLogDispEsts.
        # The public setter would re-estimate this variance from the subset.
        dds@dispersionFunction <- fn
        dds <- DESeq2::estimateDispersionsGeneEst(dds, quiet = TRUE, modelMatrix = X)
        S4Vectors::mcols(dds)$dispFit <- fn(S4Vectors::mcols(dds)$baseMean)
        dds <- DESeq2::estimateDispersionsMAP(dds, quiet = TRUE, dispPriorVar = prior, modelMatrix = X)
    } else {
        dds <- DESeq2::estimateDispersions(dds, modelMatrix = X, fitType = mode, minmu = minmu)
        if (args[[5L]] == "freeze")
            saveRDS(DESeq2::dispersionFunction(dds), trend.path, compress = FALSE)
    }
    # A parametric request can fall back to a local trend inside DESeq2.
    actual <- attr(DESeq2::dispersionFunction(dds), "fitType", exact = TRUE)
    if (length(actual) != 1L || !actual %in% trends) stop("Missing or unknown fitted dispersion trend")
    alpha <- DESeq2::dispersions(dds)
    if (length(alpha) != genes || any(is.nan(alpha)) || any(is.na(alpha) != zero) ||
        any(!is.finite(alpha[!zero]) | alpha[!zero] <= 0))
        stop("Expected a finite positive dispersion for every nonzero row and NA for all-zero rows")
    response <- cbind(index, alpha)
}

metadata <- c(R_version = as.character(getRversion()), DESeq2_version = version,
              mode = mode, actual_fit_type = actual)
writeLines(paste(names(metadata), metadata, sep = "\t"), file.path(directory, "metadata.tsv"))
formatted <- matrix(sprintf("%.17g", response), nrow = genes)
utils::write.table(formatted, file.path(directory, "response.tsv"), sep = "\t",
                   quote = FALSE, row.names = FALSE, col.names = FALSE, na = "NA")
