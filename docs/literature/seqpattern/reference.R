# SPDX-License-Identifier: GPL-3.0-or-later
# Extract only the numerical plotting helper, without loading the package.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
expressions <- parse(file = args[1L], keep.source = FALSE)
target <- Filter(function(expr) {
    is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
        identical(expr[[2L]], as.name(".plot.windowed.average"))
}, as.list(expressions))
stopifnot(length(target) == 1L, identical(target[[1L]][[3L]][[1L]], as.name("function")))
root <- args[2L]
read_tsv <- function(path) read.delim(path, quote = "", stringsAsFactors = FALSE)
write_tsv <- function(data, path) {
    write.table(data, path, row.names = FALSE, sep = "\t", quote = FALSE)
}

capture <- function(events, spans, population, up, down, window, show_legend) {
    # Capture line coordinates and nominal axes before any device-specific
    # graphics expansion. Do not create a graphics device or an image file.
    calls <- character()
    frame <- NULL
    series <- list()
    colors <- paste0("color", seq_along(spans))
    scope <- new.env(parent = baseenv())
    scope$plot <- function(x, y, xlim, ylim, type, xlab, ylab, ...) {
        stopifnot(type == "n", xlab == "Distance to reference point (bp)",
                  ylab == "Relative frequency")
        calls <<- c(calls, "frame")
        frame <<- data.frame(x_min = xlim[1L], x_max = xlim[2L],
                             y_min = ylim[1L], y_max = ylim[2L])
    }
    scope$lines <- function(x, y, type, col, ...) {
        index <- length(series) + 1L
        stopifnot(type == "l", col == colors[index], length(x) == length(y))
        calls <<- c(calls, "line")
        series[[index]] <<- data.frame(series = names(spans)[index], midpoint = x, frequency = y)
    }
    scope$legend <- function(x, legend, bty, horiz, col, ...) {
        stopifnot(x == "top", identical(legend, names(spans)), bty == "n",
                  isTRUE(horiz), identical(col, colors))
        calls <<- c(calls, "legend")
    }
    scope$abline <- function(v, lty) {
        stopifnot(v == 0, lty == "dashed")
        calls <<- c(calls, "zero")
    }
    eval(target[[1L]], envir = scope)
    scope$.plot.windowed.average(events, population, spans, up, down,
                                 smoothingWindow = window, color = colors,
                                 plotLegend = show_legend, addReferenceLine = TRUE)
    expected <- c("frame", rep("line", length(spans)), if (show_legend) "legend", "zero")
    stopifnot(identical(calls, expected))
    list(frame = frame, points = do.call(rbind, series))
}

cases <- read_tsv(file.path(root, "cases.tsv"))
for (i in seq_len(nrow(cases))) {
    spec <- cases[i, ]
    folder <- file.path(root, spec$name)
    curves <- read_tsv(file.path(folder, "curves.tsv"))
    sparse <- read_tsv(file.path(folder, "sparse.tsv"))
    spans <- setNames(curves$span, curves$series)
    events <- lapply(names(spans), function(name) {
        rows <- sparse[sparse$series == name, ]
        data.frame(position = rep(as.integer(rows$position), as.integer(rows$count)))
    })
    # Mirror the public wrapper's rounding and smoothing defaults.
    up <- if (is.na(spec$up)) round(spec$length / 2) else spec$up
    down <- spec$length - up
    window <- if (is.na(spec$window)) 1L else spec$window
    dense <- capture(events, spans, spec$population, up, down, 1L, FALSE)
    bins <- capture(events, spans, spec$population, up, down, window, length(spans) > 1L)
    write_tsv(dense$points, file.path(folder, "reference-dense.tsv"))
    write_tsv(bins$points, file.path(folder, "reference-profile.tsv"))
    write_tsv(bins$frame, file.path(folder, "reference-frame.tsv"))
}
