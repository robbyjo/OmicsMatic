# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla oracle.R input.tsv NEW [r049]
# Capture qqman 0.1.9's drawing arguments. No Java-derived coordinates are used.
# The four .bin files are headerless little-endian doubles in drawing order.
# Require successful exit and metadata.tsv before using any output.

precise <- function(x) sprintf("%.17g", x)

read_gwas <- function(path) {
    header <- strsplit(readLines(path, n=1L, warn=FALSE), "\t", fixed=TRUE)[[1L]]
    types <- c(CHR="numeric", BP="numeric", SNP="character", P="numeric")
    if (anyDuplicated(header) || !all(names(types) %in% header))
        stop("Supply a tab-separated header with unique CHR, BP, SNP and P columns.")
    classes <- unname(types[header])
    classes[is.na(classes)] <- "NULL"
    read.delim(path, colClasses=classes, check.names=FALSE, quote="", comment.char="",
               na.strings=character(), fill=FALSE, row.names=NULL, stringsAsFactors=FALSE)
}

observe <- function(input, out, study) {
    dest <- function(name) file.path(out, name)
    emit <- function(x, name)
        write.table(x, dest(name), sep="\t", quote=FALSE, row.names=FALSE)
    doubles <- function(x, con)
        writeBin(as.double(x), con, size=8L, endian="little")

    # Retain the installed functions and namespace. Only the graphics calls
    # on these local copies are intercepted. The null device supplies axis
    # scales without rendering millions of points.
    man <- qqman::manhattan
    qq <- qqman::qq
    stopifnot(identical(environment(man), environment(qq)))
    hooks <- new.env(parent=environment(man))
    environment(man) <- hooks
    environment(qq) <- hooks
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add=TRUE)

    meta <- list(qqman=as.character(packageVersion("qqman")), R=as.character(getRversion()),
                 mode=if (study) "r049" else "default")
    groups <- list()
    ticks <- NULL
    phase <- "manhattan"
    hooks$plot <- function(x, y=NULL, xlim, ylim, xaxs="r", yaxs="r", ...) {
        graphics::plot.new()
        graphics::plot.window(xlim=xlim, ylim=ylim, xaxs=xaxs, yaxs=yaxs)
        keys <- paste0(phase, c("_xmin", "_xmax", "_ymin", "_ymax"))
        meta[keys] <<- as.list(precise(c(xlim, ylim)))
        if (phase == "qq") {
            stopifnot(length(x) > 0L, length(x) == length(y))
            doubles(x, dest("expected.bin"))
            doubles(y, dest("observed.bin"))
            meta$qq_points <<- length(x)
        }
        invisible(NULL)
    }
    hooks$axis <- function(side, at, labels, ...) {
        stopifnot(side == 1L)
        if (missing(at)) {
            at <- graphics::axTicks(side)
            labels <- precise(at)
        }
        ticks <<- data.frame(label=as.character(labels), at=precise(at))
        invisible(at)
    }
    hooks$points <- function(x, y, col, ...) {
        stopifnot(phase == "manhattan", length(x) == length(y), length(col) == 1L)
        doubles(x, xb)
        doubles(y, yb)
        i <- length(groups) + 1L
        groups[[i]] <<- data.frame(index=i, count=length(x), color=col)
        invisible(NULL)
    }
    hooks$abline <- function(a=NULL, b=NULL, h=NULL, col, ...) {
        if (phase == "qq") {
            stopifnot(col == "red", length(a) == 1L, length(b) == 1L)
            meta$diagonal_intercept <<- precise(a)
            meta$diagonal_slope <<- precise(b)
        } else {
            stopifnot(length(h) == 1L, col %in% c("blue", "red"))
            key <- if (col == "blue") "suggestiveline" else "genomewideline"
            meta[[key]] <<- precise(h)
        }
        invisible(NULL)
    }

    data <- read_gwas(input)
    if (!nrow(data)) stop("Supply at least one GWAS row.")
    xb <- file(dest("x.bin"), "wb")
    on.exit(close(xb), add=TRUE)
    yb <- file(dest("y.bin"), "wb")
    on.exit(close(yb), add=TRUE)
    if (study) man(data, suggestiveline=-log10(1e-6)) else man(data)
    groups <- do.call(rbind, groups)
    meta$manhattan_points <- sum(groups$count)
    stopifnot(meta$manhattan_points == nrow(data), nrow(ticks) > 0L)
    p <- data$P
    rm(data)
    invisible(gc())
    phase <- "qq"
    qq(p)
    stopifnot(all(c("suggestiveline", "genomewideline", "diagonal_intercept",
                    "diagonal_slope", "qq_points") %in% names(meta)))
    emit(ticks, "ticks.tsv")
    emit(groups, "groups.tsv")
    emit(data.frame(key=names(meta), value=unlist(meta, use.names=FALSE)), "metadata.tsv")
}

main <- function(args) {
    if (!(length(args) %in% 2:3) || (length(args) == 3L && args[3] != "r049"))
        stop("Usage: Rscript --vanilla oracle.R input.tsv NEW [r049]")
    if (!requireNamespace("qqman", quietly=TRUE) || packageVersion("qqman") != "0.1.9") {
        message("SKIP3. Set R_LIBS_USER to a library containing qqman 0.1.9 and calibrate.")
        quit(status=3L)
    }
    input <- normalizePath(args[1], mustWork=TRUE)
    if (!dir.create(args[2], showWarnings=FALSE))
        stop("Choose a new writable output directory under an existing parent.")
    observe(input, args[2], length(args) == 3L)
}

tryCatch(main(commandArgs(TRUE)), error=function(e) {
    message("FAIL2. ", conditionMessage(e),
            " Check the input and R library. Discard any partial outputs and retry in a new directory.")
    quit(status=2L)
})
