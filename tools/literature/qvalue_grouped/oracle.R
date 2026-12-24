# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla oracle.R SOURCE_DIR INPUT_TSV OUT_NEW_DIR CASE
# The caller verifies the three unmodified Bioconductor qvalue 2.30.0 files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Expected SOURCE_DIR INPUT_TSV OUT_NEW_DIR CASE")
destination <- args[3]
scenario <- args[4]
if (!scenario %in% c("default", "pi0", "bootstrap", "single", "pfdr", "truncated", "lfdr", "grid"))
    stop("Unknown comparison case")
if (file.exists(destination)) stop("Supply a new output directory")

stock <- new.env()
for (name in c("pi0est", "lfdr", "qvalue")) {
    source(file.path(args[1], paste0(name, ".R")), local = stock)
    if (!is.function(stock[[name]])) stop("Missing upstream function ", name)
}

data <- read.delim(args[2], colClasses = c("integer", "numeric"), check.names = FALSE,
                   na.strings = "NA", quote = "", comment.char = "", fill = FALSE)
if (!identical(names(data), c("family", "p")) || !nrow(data) ||
    anyNA(data$family) || any(data$family < 1L))
    stop("Expected family and p with positive integer family labels")

fit <- function(p) {
    switch(scenario,
        default = stock$qvalue(p),
        pi0 = stock$pi0est(p),
        bootstrap = stock$pi0est(p, pi0.method = "bootstrap"),
        single = stock$qvalue(p, lambda = 0.85, lfdr.out = FALSE),
        pfdr = stock$qvalue(p, pi0 = 0.9, pfdr = TRUE, lfdr.out = FALSE),
        truncated = stock$qvalue(p / max(p, na.rm = TRUE), lfdr.out = FALSE),
        lfdr = list(pi0 = 1, lfdr = stock$lfdr(p, pi0 = 1)),
        grid = stock$pi0est(p, lambda = seq(0.1, 0.9, 0.1)))
}

# Keep missing input rows in the same positions as the original R calls.
# A computed NaN (e.g. positive FDR at p=0) is distinct from a missing value.
axis <- function(x, n) {
    if (is.null(x)) return(rep(NA_real_, n))
    if (length(x) != n) stop("Unexpected upstream output length")
    as.numeric(x)
}
compare_family <- function(index) {
    family <- data$family[index[1]]
    p <- data$p[index]
    diagnostics <- character()
    x <- tryCatch(withCallingHandlers(fit(p), warning = function(w) {
        diagnostics <<- c(diagnostics, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error = function(e) e)
    failed <- inherits(x, "error")
    if (failed) {
        diagnostics <- c(diagnostics, conditionMessage(x))
        x <- list(pi0 = NA_real_)
    }
    message <- if (length(diagnostics)) {
        gsub("[\t\r\n\"]+", " ", paste(diagnostics, collapse = " | "))
    } else NA_character_
    labels <- data.frame(family = family, n = sum(!is.na(p)), pi0 = x$pi0, pi1 = 1 - x$pi0,
                         status = if (failed) "FAILED" else "OK", diagnostic = message)
    rows <- data.frame(row = index, family = family, qvalue = axis(x[["qvalues"]], length(p)),
                       lfdr = axis(x[["lfdr"]], length(p)))
    lambda <- as.numeric(x[["lambda"]])
    curve <- data.frame(family = rep(family, length(lambda)), lambda = lambda,
                        pi0_lambda = axis(x[["pi0.lambda"]], length(lambda)),
                        pi0_smooth = axis(x[["pi0.smooth"]], length(lambda)))
    list(labels = labels, rows = rows, curve = curve)
}

groups <- split(seq_len(nrow(data)), factor(data$family, levels = unique(data$family)))
results <- lapply(groups, compare_family)
combine <- function(key) do.call(rbind, lapply(results, "[[", key))
write_table <- function(table, file) {
    for (k in names(table)) {
        x <- table[[k]]
        if (is.double(x)) table[[k]] <- ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA", sprintf("%.17g", x)))
    }
    write.table(table, file.path(destination, file), sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
rows <- combine("rows")
if (!dir.create(destination, recursive = TRUE)) stop("Cannot create the output directory")
write_table(rows[order(rows$row), , drop = FALSE], "rows.tsv")
write_table(combine("labels"), "families.tsv")
write_table(combine("curve"), "lambda.tsv")
