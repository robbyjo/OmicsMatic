#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Offline comparison with the study or GenomicSEM paLDSC function. The caller
# must verify the source hash and supply S and V on matching scales in LDSC order.

skip <- function(message) {
    cat("SKIP3.", message, "Restore the required files or packages and retry.\n", file = stderr())
    quit(save = "no", status = 3L)
}

read_square <- function(path) {
    data <- read.delim(path, header = TRUE, row.names = NULL, check.names = FALSE,
                       colClasses = "character", na.strings = NULL, quote = "",
                       comment.char = "", fill = FALSE, fileEncoding = "UTF-8")
    labels <- names(data)[-1L]
    if (nrow(data) == 0L || nrow(data) != length(labels) ||
        anyDuplicated(labels) || any(!nzchar(labels)) || !identical(data[[1L]], labels))
        stop("Expected a square matrix with matching ordered row and column labels in ", path)
    x <- as.matrix(data[-1L])
    storage.mode(x) <- "double"
    rownames(x) <- labels
    if (!all(is.finite(x))) stop("Nonfinite matrix entry in ", path)
    x
}

read_function <- function(path, env) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    start <- grep("^\\s*paLDSC\\s*<-\\s*function\\s*\\(", lines)
    if (length(start) != 1L) stop("Expected one paLDSC definition in ", path)
    # Never execute the study's package setup, argument parser or example run.
    input <- textConnection(lines[start:length(lines)])
    on.exit(close(input))
    expr <- parse(file = input, n = 1L, keep.source = FALSE)[[1L]]
    if (!is.call(expr) || !identical(expr[[1L]], as.name("<-")) ||
        !identical(expr[[2L]], as.name("paLDSC")) ||
        !identical(expr[[3L]][[1L]], as.name("function")))
        stop("Unrecognized paLDSC assignment")
    eval(expr, envir = env)
}

run <- function(args) {
    if (length(args) != 9L)
        stop("Usage: compare.R SOURCE S.tsv V.tsv NEWDIR SEED REPLICATES PERCENTILE DIAGONAL FA")
    for (path in args[1:3]) if (!file.exists(path)) skip(paste("Missing", path))
    out <- args[4L]
    if (file.exists(out) || !dir.exists(dirname(out))) stop("Use a new directory under an existing parent")
    seed <- as.integer(args[5L])
    r <- as.integer(args[6L])
    p <- as.numeric(args[7L])
    if (is.na(seed) || seed != as.numeric(args[5L]) || is.na(r) || r < 1L ||
        r != as.numeric(args[6L]) || !is.finite(p) || p < 0 || p > 1 ||
        !all(args[8:9] %in% c("true", "false")))
        stop("Check integer seed and replication count, percentile in [0,1] and true/false flags")
    diagonal <- args[8L] == "true"
    factors <- args[9L] == "true"

    s <- read_square(args[2L])
    v <- read_square(args[3L])
    k <- nrow(s)
    if (nrow(v) != k * (k + 1) / 2) stop("V must cover the full lower triangle of S including its diagonal")
    packages <- c("ggplot2", "MASS", "matrixStats", "gdata", "psych", "egg", "ggpubr", "Matrix")
    missing <- setdiff(packages, installed.packages()[, "Package"])
    if (length(missing)) skip(paste("Missing packages", paste(missing, collapse = ", ")))

    # Both originals print plots but do not return the numerical results. Keep
    # the caller's frame at print time without changing the function body.
    env <- new.env(parent = globalenv())
    env$install.packages <- function(...) skip("Automatic installation disabled.")
    env$print <- function(...) {
        env$frame <- parent.frame()
        base::print(...)
    }
    read_function(args[1L], env)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
    env$paLDSC(s, v, r = r, p = p, diag = diagonal, fa = factors, save.pdf = FALSE)
    frame <- env$frame
    if (!is.environment(frame)) stop("No paLDSC results captured")

    # Preserve the source's crossing result, including Inf and its FA fallback.
    get_result <- function(name) get(name, envir = frame, inherits = FALSE)
    fmt <- function(values) sprintf("%.17g", as.numeric(values))
    extract <- function(mode, tag, threshold, observed) {
        draws <- as.matrix(get_result(paste0("EIG", tag)))
        obs <- get_result(observed)
        limit <- get_result(threshold)
        count <- get_result(paste0("nfactPA", tag))
        if (!identical(dim(draws), c(k, r)) || length(obs) != k ||
            length(limit) != k || length(count) != 1L)
            stop("Unexpected paLDSC dimensions in ", mode)
        list(original = data.frame(mode = mode, rank = seq_len(k), observed = fmt(obs),
                                  threshold = fmt(limit), source_count = fmt(count)),
             draws = data.frame(mode = mode, replicate = rep(seq_len(r), each = k),
                                rank = rep(seq_len(k), r), eigenvalue = fmt(draws)))
    }
    results <- list(extract("FULL", "", "Parallel_values", "Observed_PCA_values"))
    if (diagonal)
        results$diag <- extract("DIAGONAL", "d", "Paralleld_values", "Observed_PCA_values")
    if (factors)
        results$fa <- extract("FA_FULL", "fa", "Parallel_fa_values", "Observed_FA_values")
    if (factors && diagonal)
        results$both <- extract("FA_DIAGONAL", "dfa", "Parallel_dfa_values", "Observed_FA_values")

    if (!dir.create(out, recursive = FALSE)) stop("Cannot create output directory ", out)
    for (table in c("original", "draws")) {
        rows <- do.call(rbind, lapply(results, "[[", table))
        write.table(rows, file.path(out, paste0(table, ".tsv")), sep = "\t",
                    row.names = FALSE, col.names = TRUE, quote = FALSE)
    }
}

tryCatch(run(commandArgs(trailingOnly = TRUE)), error = function(e) {
    cat("FAIL2.", conditionMessage(e), "Check the pinned source and inputs before retrying.\n",
        file = stderr())
    quit(save = "no", status = 2L)
})
