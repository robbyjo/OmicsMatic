# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
library_dir <- args[1]
version <- args[2]
work <- args[3]
out <- args[4]
if (nzchar(library_dir)) .libPaths(c(library_dir, .libPaths()))
tryCatch({
    if (nzchar(library_dir) && !dir.exists(file.path(library_dir, "mvMAPIT")))
        stop("mvMAPIT is absent from the requested library")
    loadNamespace("mvMAPIT")
    actual <- as.character(utils::packageVersion("mvMAPIT"))
    if (actual != version) stop("requested ", version, ", observed ", actual)
}, error = function(e) {
    message("Original mvMAPIT prerequisite: ", conditionMessage(e))
    quit(status = 3L)
})

run <- function() {
    # All IDs have already been checked in Java. Read ID columns as literal text.
    x_table <- read.delim(args[5], colClasses = c("character", rep("numeric", as.integer(args[6]))),
                          check.names = FALSE, quote = "", comment.char = "", na.strings = NULL)
    x <- as.matrix(x_table[, -1L, drop = FALSE])
    rownames(x) <- x_table[[1L]]
    aligned <- as.matrix(read.delim(file.path(work, "aligned.tsv"), header = FALSE,
                                    colClasses = "numeric", quote = "", comment.char = ""))
    y <- aligned[1L, , drop = FALSE]
    rownames(y) <- "P1"
    z <- if (nrow(aligned) > 1L) aligned[-1L, , drop = FALSE] else NULL
    if (!is.null(z)) {
        design <- cbind(1, t(z))
        if (qr(design)$rank != ncol(design))
            stop("Covariates must have full rank with the intercept. Remove constant or collinear covariates")
    }
    selected <- readLines(file.path(work, "focal.txt"), warn = FALSE, encoding = "UTF-8")
    requested <- rownames(x) %in% selected
    retained <- apply(x, 1L, stats::var) != 0
    if (sum(retained) < 2L) stop("Supply at least two variable background variants")
    if (!any(retained & requested)) stop("Every requested focal variant is constant; select a polymorphic variant")
    # mvmapit removes constant rows internally but accepts indices in the resulting matrix.
    index <- if (args[12] == "subset") which(requested[retained]) else NULL
    notes <- character()
    model <- withCallingHandlers(
        mvMAPIT::mvmapit(X = x, Y = y, Z = z, test = args[8], threshold = as.numeric(args[9]),
                        accuracy = as.numeric(args[10]), cores = as.integer(args[11]), variantIndex = index),
        warning = function(w) {
            notes <<- unique(c(notes, conditionMessage(w)))
            invokeRestart("muffleWarning")
        })
    expected <- rownames(x)[retained]
    aligned_column <- function(table, column) {
        if (!is.data.frame(table) || anyDuplicated(table$id) ||
            !setequal(expected, table$id) || !all(table$trait == "P1") || !column %in% names(table))
            stop("Unexpected original results schema for ", column)
        table[[column]][match(rownames(x), table$id)]
    }
    p <- aligned_column(model$pvalues, "p")
    pve <- aligned_column(model$pves, "PVE")
    status <- rep("completed", nrow(x))
    status[!is.finite(p) | p < 0 | p > 1] <- "unreportable-p"
    status[!retained] <- "monomorphic"
    status[!requested] <- "not-requested"
    tab <- data.frame(variant = rownames(x), trait = args[7], p_value = p, pve = pve,
                      stringsAsFactors = FALSE, check.names = FALSE)
    if (version == "2.0.4") {
        tab$interaction_variance <- aligned_column(model$vc, "VC")
        tab$normal_se <- aligned_column(model$vc, "SE")
    }
    tab$status <- status
    if (any(!retained)) notes <- c(notes, sprintf("The package removed %d constant variants before testing.", sum(!retained)))
    if (any(status == "unreportable-p"))
        notes <- c(notes, sprintf("%d requested polymorphic variants returned an undefined or out-of-range p-value. Review phenotype variation, collinearity and upstream numerical diagnostics.",sum(status == "unreportable-p")))
    if (any(p == 0 & status == "completed", na.rm = TRUE))
        notes <- c(notes, "A returned p-value is zero at runtime precision. Inspect the fitted model and numerical precision before reporting it.")
    if (any(!is.finite(pve[retained & requested])))
        notes <- c(notes, "An original PVE is nonfinite. Inspect genotype and phenotype variation and the residual degrees of freedom.")
    if (version == "2.0.4" && args[8] != "normal")
        notes <- c(notes, "The 2.0.4 variance-component columns come from the final Davies fit. Its standard errors can be unavailable and untested hybrid rows can contain initialized values. Interpret these fields with the test and p-value.")
    if (length(notes)) writeLines(gsub("[\r\n]+", " ", notes), file.path(out, "upstream-warnings.txt"))
    options(digits = 17)
    write.table(tab, file.path(out, "results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
    info <- c(R = R.version.string, mvMAPIT = version, CompQuadForm = as.character(packageVersion("CompQuadForm")),
              RcppArmadillo = as.character(packageVersion("RcppArmadillo")), package_library = find.package("mvMAPIT"))
    writeLines(paste(names(info), info, sep = "\t"), file.path(out, "runtime.tsv"))
}
tryCatch(run(), error = function(e) {
    message("Original mvMAPIT analysis: ", conditionMessage(e))
    quit(status = 2L)
})
