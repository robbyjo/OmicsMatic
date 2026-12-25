# SPDX-License-Identifier: GPL-3.0-or-later
# Trace the original GATK plotting functions without opening a graphics device.
# Supply the unmodified CNVPlottingLibrary.R and PlotModeledSegments.R in refs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8L) {
    stop("Usage: plot_reference.R refs segments ratios|NONE hets|NONE dictionary minLength maxCopyRatio newDirectory")
}
refs <- args[1L]
segmentsFile <- args[2L]
input <- function(path) if (path == "NONE") "null" else normalizePath(path, mustWork = TRUE)
ratios <- input(args[3L])
hets <- input(args[4L])
minLength <- as.numeric(args[6L])
maximum <- as.numeric(args[7L])
out <- args[8L]
stopifnot(file.exists(segmentsFile), ratios != "null" || hets != "null",
          is.finite(minLength), minLength >= 0, minLength == floor(minLength),
          !is.na(maximum), maximum > 0, !file.exists(out))

# Reproduce the Java wrapper's display dictionary, retaining its ordering.
# The input tables stay intact even when a segment lacks a display offset.
sq <- readLines(args[5L], warn = FALSE)
fields <- strsplit(sq[startsWith(sq, "@SQ\t")], "\t", fixed = TRUE)
tag <- function(row, prefix) {
    found <- row[startsWith(row, prefix)]
    stopifnot(length(found) == 1L)
    substring(found, nchar(prefix) + 1L)
}
ids <- vapply(fields, tag, character(1), prefix = "SN:")
sizes <- as.numeric(vapply(fields, tag, character(1), prefix = "LN:"))
stopifnot(all(is.finite(sizes)), all(sizes > 0), all(nzchar(ids)), !anyDuplicated(ids))
keep <- sizes >= minLength
stopifnot(any(keep))
ids <- ids[keep]
sizes <- sizes[keep]

# Evaluate only the function definition from the plotting driver. This avoids
# its package imports, global error handler, argument parser and top-level call.
upstream <- new.env(parent = baseenv())
sys.source(file.path(refs, "CNVPlottingLibrary.R"), envir = upstream)
driver <- parse(file.path(refs, "PlotModeledSegments.R"), keep.source = FALSE)
isWriter <- function(expr) {
    is.call(expr) && as.character(expr[[1L]])[1L] %in% c("=", "<-") &&
        identical(expr[[2L]], as.name("WriteModeledSegmentsPlot")) &&
        is.call(expr[[3L]]) && identical(expr[[3L]][[1L]], as.name("function"))
}
index <- which(vapply(driver, isWriter, logical(1)))
stopifnot(length(index) == 1L)
eval(driver[[index]], envir = upstream)
upstream$contig_ends <- cumsum(sizes)
upstream$contig_starts <- c(0, head(upstream$contig_ends, -1L))
upstream$maximum_copy_ratio <- maximum
upstream$point_size_copy_ratio <- 0.2
upstream$point_size_allele_fraction <- 0.4
upstream$output_file <- file.path(out, "virtual-device.png")
upstream$ReadTSV <- function(tsv_file) {
    lines <- readLines(tsv_file, warn = FALSE)
    read.delim(text = lines[!startsWith(lines, "@")], check.names = FALSE,
               stringsAsFactors = FALSE, colClasses = c(CONTIG = "character"),
               quote = "", comment.char = "")
}

state <- new.env(parent = emptyenv())
state$draws <- list()
state$boxes <- list()
state$axes <- list()
state$opened <- FALSE
state$closed <- FALSE
upstream$png <- function(filename, ...) {
    stopifnot(identical(filename, upstream$output_file), !state$opened)
    state$opened <- TRUE
}
upstream$par <- function(...) invisible(NULL)
upstream$dev.off <- function(...) {
    stopifnot(state$opened, !state$closed, is.null(state$line))
    state$closed <- TRUE
}
# The upstream writer verifies that the device produced a file. Only its
# private virtual path is special. All actual input paths must exist.
upstream$file.exists <- function(paths) {
    vapply(paths, function(path) {
        if (path == upstream$output_file) return(state$closed)
        path != "null" && base::file.exists(path)
    }, logical(1), USE.NAMES = FALSE)
}
upstream$SetUpPlot <- function(sample_name, y.lab, y.min, y.max, ...) {
    state$track <- switch(y.lab, "denoised copy ratio" = "COPY_RATIO",
                          "alternate-allele fraction" = "ALT_FRACTION",
                          stop("Unknown GATK axis"))
    state$axes[[length(state$axes) + 1L]] <- data.frame(track = state$track, maximum = y.max)
}
# Capture the original loop index directly, including skipped zero-point
# segments. Record every vector element before clipping, even a trailing NA.
upstream$points <- function(x, y, ...) {
    s <- parent.frame()[["s"]]
    stopifnot(length(s) == 1L, length(x) == length(y), is.null(state$line))
    state$segment <- s
    state$boxIndex <- 0L
    state$draws[[length(state$draws) + 1L]] <- data.frame(
        track = state$track, segment = s, genome_position = x, value = y)
}
upstream$segments <- function(x0, y0, x1, y1, ...) {
    s <- parent.frame()[["s"]]
    stopifnot(identical(s, state$segment), is.null(state$line),
              identical(y0, y1))
    state$line <- list(start = x0, end = x1, median = y0)
}
upstream$rect <- function(xleft, ybottom, xright, ytop, ...) {
    s <- parent.frame()[["s"]]
    stopifnot(identical(s, state$segment), !is.null(state$line),
              identical(xleft, state$line$start), identical(xright, state$line$end))
    state$boxIndex <- state$boxIndex + 1L
    labels <- if (state$track == "COPY_RATIO") "COPY_RATIO" else c("MINOR", "MAJOR")
    state$boxes[[length(state$boxes) + 1L]] <- data.frame(
        track = labels[[state$boxIndex]], segment = state$segment,
        start = xleft, end = xright, low = ybottom, median = state$line$median, high = ytop)
    state$line <- NULL
}

upstream$WriteModeledSegmentsPlot("reference", hets, ratios, segmentsFile,
                                  as.list(ids), as.list(sizes), out, "reference")
stopifnot(state$closed, length(state$axes) == sum(c(hets, ratios) != "null"))
writeTrace <- function(name, pieces, columns) {
    tab <- if (length(pieces)) do.call(rbind, pieces) else {
        empty <- as.data.frame(matrix(nrow = 0L, ncol = length(columns)))
        names(empty) <- columns
        empty
    }
    stopifnot(identical(names(tab), columns))
    for (field in names(tab)) if (is.numeric(tab[[field]])) {
        value <- tab[[field]]
        tab[[field]] <- ifelse(is.na(value), "NA", sprintf("%.17g", value))
    }
    write.table(tab, file.path(out, name), quote = FALSE, sep = "\t", na = "NA", row.names = FALSE)
}
stopifnot(dir.create(out, recursive = TRUE))
writeTrace("draws.tsv", state$draws, c("track", "segment", "genome_position", "value"))
writeTrace("boxes.tsv", state$boxes, c("track", "segment", "start", "end", "low", "median", "high"))
writeTrace("axes.tsv", state$axes, c("track", "maximum"))
