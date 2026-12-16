# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
if (nzchar(args[3])) .libPaths(c(args[3], .libPaths()))
skip <- function(message) {
    cat("SKIP3. ", message, "\n", sep="")
    quit(status=3L)
}
if (!requireNamespace("gaston", quietly=TRUE) ||
    packageDescription("gaston", fields="Version") != "1.6") {
    skip("Install CRAN gaston 1.6 and its Rcpp dependencies or select its --r-library.")
}

analyse <- function() {
    input <- args[1]
    work <- args[2]
    column <- args[4]
    thinning <- args[5] == "true"
    level <- as.numeric(args[6])
    connection <- if (grepl("\\.gz$", input, ignore.case=TRUE)) gzfile(input, "rt") else file(input, "rt")
    on.exit(close(connection), add=TRUE)
    header <- readLines(connection, n=1L, warn=FALSE)
    if (length(header) == 0L) stop("Missing TSV header")
    columns <- strsplit(header, "\t", fixed=TRUE)[[1]]
    idx <- which(columns == column)
    if (length(idx) != 1L) stop("Expected exactly one p-value column named ", column)
    classes <- rep("NULL", length(columns))
    classes[idx] <- "numeric"
    # Read only the chosen column of a wide association file.
    input_data <- read.table(connection, header=FALSE, sep="\t", quote="", comment.char="",
        col.names=columns, colClasses=classes, check.names=FALSE, fill=FALSE,
        na.strings=c("", ".", "NA", "NaN"))
    p <- input_data[[1]]
    if (any(!is.na(p) & (!is.finite(p) | p < 0 | p > 1))) stop("p-values must lie in [0,1]")
    if (!any(p > 0, na.rm=TRUE)) skip("No positive p-values to plot. Check the input and p-value column.")
    if (thinning && sum(p > 0, na.rm=TRUE) > 1) {
        limits <- range(p[p > 0 & !is.na(p)])
        if (diff(-log10(limits)) == 0) skip("The gaston thinning grid needs two distinct observed coordinates. Use --thinning false.")
    }
    output_pdf <- list(file=file.path(work, "qq.pdf"))
    if ("timestamp" %in% names(formals(grDevices::pdf))) output_pdf$timestamp <- FALSE
    do.call(grDevices::pdf, output_pdf)
    on.exit(grDevices::dev.off(), add=TRUE)
    grDevices::dev.control(displaylist="enable")
    withCallingHandlers(gaston::qqplot.pvalues(p, CB.level=level, thinning=thinning),
        warning=function(w) { cat("WARNING. ", conditionMessage(w), "\n", sep=""); invokeRestart("muffleWarning") })
    drawing <- as.list(grDevices::recordPlot()[[1]])
    calls <- lapply(drawing, function(operation) operation[[2]])
    is_call <- function(call, name) is.list(call[[1]]) && identical(call[[1]]$name, name)
    find_one <- function(test) {
        hits <- Filter(test, calls)
        if (length(hits) != 1L) stop("Unexpected R graphics display list for gaston 1.6")
        hits[[1]]
    }
    points <- find_one(function(call) is_call(call, "C_plotXY") && identical(call[[3]], "p"))[[2]]
    polygon <- find_one(function(call) is_call(call, "C_polygon"))
    x <- polygon[[2]]
    y <- polygon[[3]]
    if (length(x) != 400L || length(y) != 400L || !identical(x[1:200], rev(x[201:400])))
        stop("Unexpected confidence polygon from gaston 1.6")
    emit <- function(table, name) write.table(table, file.path(work, name), quote=FALSE, row.names=FALSE, sep="\t")
    options(digits=17)
    emit(data.frame(expected_neg_log10_p=points$x, observed_neg_log10_p=points$y), "points.tsv")
    emit(data.frame(expected_neg_log10_p=x[1:200], lower_neg_log10_p=y[1:200], upper_neg_log10_p=rev(y[201:400])), "band.tsv")
    emit(data.frame(input=length(p), missing=sum(is.na(p)), zero=sum(p == 0, na.rm=TRUE),
                    positive=sum(p > 0, na.rm=TRUE), displayed=length(points$x)), "counts.tsv")
    emit(data.frame(package="gaston", version=as.character(packageVersion("gaston")), R=R.version.string,
                    thinning=thinning, confidence_level=level), "runtime.tsv")
}
tryCatch(analyse(), error=function(e) {
    cat("FAIL2. ", conditionMessage(e), "\n", sep="")
    quit(status=2L)
})
