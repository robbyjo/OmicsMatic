a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 14L)
method <- a[1]
version <- a[2]
dest <- a[4]
if (nzchar(a[5])) {
    if (!dir.exists(a[5])) {
        message("The selected R library does not exist.")
        quit(status = 3L)
    }
    .libPaths(c(a[5], .libPaths()))
}
loaded <- tryCatch({ loadNamespace("dreamlet"); TRUE }, error = function(e) {message(conditionMessage(e)); FALSE})
if (!loaded || as.character(packageVersion("dreamlet")) != version) {
    message("The selected library must load dreamlet ", version, " and its dependencies.")
    quit(status = 3L)
}
suppressPackageStartupMessages(library(dreamlet))
options(digits = 17)
write_table <- function(x, name) {
    write.table(x, file.path(dest, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
save_result <- function(x, name) saveRDS(x, file.path(dest, name))
fallback <- function(value, default) if (nzchar(value)) value else default
notices <- character()
notice <- function(text) notices <<- unique(c(notices, text))

check_formula <- function(text, columns) {
    allowed <- list("~"=1L, "("=1L, "+"=1:2, "-"=1:2, "*"=2L, ":"=2L, "|"=2L, scale=1L, log=1L, log2=1L)
    check <- function(e) {
        if (is.symbol(e)) {
            if (!(as.character(e) %in% columns) || as.character(e) %in% c(".","...")) stop("Unknown model variable ", e)
        } else if (is.call(e)) {
            if (!is.symbol(e[[1]])) stop("Invalid model operator")
            op <- as.character(e[[1]])
            args <- as.list(e)[-1L]
            if (!(op %in% names(allowed)) || !(length(args) %in% allowed[[op]]) || !is.null(names(args))) stop("Unsupported operation ", op)
            lapply(args, check)
        } else if (!(is.numeric(e) && length(e) == 1L && is.finite(e))) stop("Invalid model term")
        invisible(NULL)
    }
    expr <- parse(text = text, keep.source = FALSE)
    if (length(expr) != 1L || !is.call(expr[[1]]) || !identical(expr[[1]][[1]], as.name("~"))) stop("Supply a right-hand formula")
    check(expr[[1]])
    as.formula(expr[[1]], env = new.env(parent = globalenv()))
}

report_details <- function(object, stage) {
    d <- as.data.frame(dreamlet::details(object))
    flat <- lapply(d, function(x) if (is.list(x)) vapply(x, toString, character(1)) else x)
    write_table(as.data.frame(flat, check.names = FALSE), paste0(stage, "-details.tsv"))
    failed <- ("error_initial" %in% names(d) && any(d$error_initial, na.rm = TRUE)) ||
              ("n_errors" %in% names(d) && any(d$n_errors > 0, na.rm = TRUE))
    if (failed) notice(paste("Some upstream fits failed. Inspect", paste0(stage, "-details.tsv"), "and R.log."))
}

analyse <- function() {
    sce <- readRDS(a[3])
    if (!is(sce, "SingleCellExperiment")) stop("Supply a SingleCellExperiment RDS with raw counts and cell metadata.")
    assay_name <- fallback(a[6], "counts")
    sample <- fallback(a[7], "sample_id")
    cluster <- fallback(a[8], "cluster_id")
    if (sample == cluster || !all(c(sample, cluster) %in% names(colData(sce)))) stop("Sample and cluster columns must exist and be distinct.")
    for (ids in list(rownames(sce), colnames(sce))) {
        if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Unique feature and cell names are required.")
    }
    for (key in c(sample, cluster)) {
        v <- colData(sce)[[key]]
        if (anyNA(v) || any(!nzchar(as.character(v)))) stop("Every cell needs a sample and cluster.")
    }
    if (!assay_name %in% assayNames(sce)) stop("Input assay is missing: ", assay_name)
    pb <- aggregateToPseudoBulk(sce, assay = assay_name, sample_id = sample, cluster_id = cluster,
                                fun = "sum", verbose = FALSE)
    nc <- as.matrix(cellCounts(pb))
    write_table(data.frame(sample = rownames(nc), nc, check.names = FALSE), "cell-counts.tsv")
    if (method == "aggregate") {
        save_result(pb, "pseudobulk.rds")
        return()
    }
    f <- check_formula(a[9], names(colData(sce)))
    params <- list(sceObj = pb, formula = f, normalize.method = "TMM", isCounts = TRUE, BPPARAM = BiocParallel::SerialParam())
    for (i in seq_along(a[11:14])) {
        value <- a[10+i]
        if (nzchar(value)) {
            n <- as.numeric(value)
            if (!is.finite(n) || n < 0 || (i %in% c(1,3) && n != floor(n)) || (i == 4 && n > 1)) stop("Invalid processing threshold")
            params[[c("min.cells", "min.count", "min.samples", "min.prop")[i]]] <- n
        }
    }
    processed <- do.call(processAssays, params)
    report_details(processed, "process")
    if (!length(processed)) stop("No assays survived filtering. Inspect sample counts and model design.")
    dropped <- setdiff(assayNames(pb), names(processed))
    if (length(dropped)) notice(paste("Assays removed during processing:", paste(dropped, collapse = ", ")))
    if (method == "fractions") {
        fit <- fitVarPart(processed, f, BPPARAM = BiocParallel::SerialParam())
        save_result(fit, "fractions.rds")
        result <- as.data.frame(fit)
        if (!nrow(result)) stop("No reportable variance fractions.")
        write_table(result, "fractions.tsv")
    } else {
        fit <- dreamlet(processed, f, BPPARAM = BiocParallel::SerialParam())
        result <- as.data.frame(topTable(fit, coef = a[10], number = Inf))
        if (!nrow(result)) stop("No fitted features for the requested coefficient.")
        write_table(result, "coefficients.tsv")
        if (version != "0.99.6") {
            save_result(residuals(fit), "response-residuals.rds")
            save_result(residuals(fit, processed, type = "pearson"), "pearson-residuals.rds")
        }
        save_result(fit, "model.rds")
    }
    if (isS4(fit) && "df_details" %in% slotNames(fit)) report_details(fit, "fit")
}
withCallingHandlers(analyse(), warning = function(w) notice(conditionMessage(w)))
if (length(notices)) writeLines(c("Review the upstream warnings and assay diagnostics before interpreting results.", notices),
                                file.path(dest, "warnings.txt"))
writeLines(capture.output(sessionInfo()), file.path(dest, "session.txt"))
