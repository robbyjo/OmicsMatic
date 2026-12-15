# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
target <- as.numeric(args[3])
points <- as.integer(args[4])
method <- args[5]
out <- args[7]
if (nzchar(args[6])) .libPaths(c(args[6], .libPaths()))
if (nzchar(method) && !requireNamespace("seriation", quietly = TRUE)) {
    cat("--row-seriation requires the seriation R package. Install it in the selected R library.\n")
    quit(status = 3)
}
options(digits = 17)
read_tsv <- function(path) {
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    read.delim(con, check.names = FALSE, colClasses = "character", stringsAsFactors = FALSE,
               quote = "", comment.char = "", na.strings = c("NA", "NaN", "", "."))
}
write_tsv <- function(x, name) write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
ids_ok <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
tab <- read_tsv(args[1])
times <- read_tsv(args[2])
stopifnot(nrow(tab) > 0L, ncol(tab) >= 5L, ids_ok(names(tab)), ids_ok(tab[[1]]),
          identical(names(times), c("id", "pseudotime")), ids_ok(times$id))
cells <- names(tab)[-1L]
if (!setequal(cells, times$id)) stop("The expression columns and supplied cell IDs must match exactly.")
x <- as.numeric(times$pseudotime[match(cells, times$id)])
ux <- sort(unique(x))
if (any(!is.finite(x)) || length(ux) < 4L || target > length(ux))
    stop("Need finite times, four or more distinct points and df no larger than the number of distinct times.")
grid <- if (points) seq(min(x), max(x), length.out = points) else ux
keys <- paste0("t", seq_along(grid))
genes <- tab[[1]]
m <- as.matrix(tab[-1])
storage.mode(m) <- "double"
if (any(!is.finite(m))) stop("Supply finite expression values. Resolve missing observations before smoothing.")
fitted <- matrix(NA_real_, nrow(m), length(grid), dimnames = list(genes, keys))
info <- data.frame(id=genes, df=numeric(length(genes)), spar=numeric(length(genes)),
                   lambda=numeric(length(genes)), unique_x=integer(length(genes)))
notes <- character()
withCallingHandlers({
    for (i in seq_along(genes)) {
        f <- stats::smooth.spline(x=x, y=m[i, ], df=target)
        if (length(f$x) < target) stop("The original spline grouped too many nearly equal pseudotimes for the requested df.")
        fitted[i, ] <- stats::predict(f, x=grid)$y
        if (any(!is.finite(fitted[i, ]))) stop("Nonfinite fit for ",genes[i])
        info[i, 2:5] <- list(f$df, f$spar, f$lambda, length(f$x))
    }
}, warning=function(w) {
    notes <<- unique(c(notes,conditionMessage(w)))
    invokeRestart("muffleWarning")
})
order <- seq_along(genes)
if (nzchar(method)) {
    if (length(genes) < 2L) stop("Seriation requires at least two genes.")
    set.seed(as.integer(args[8]))
    order <- seriation::get_order(seriation::seriate(stats::dist(fitted), method=method))
    if (!identical(sort(as.integer(order)),seq_along(genes))) stop("Invalid seriation order.")
}
write_tsv(data.frame(id=genes[order], fitted[order, , drop=FALSE], check.names=FALSE), "matrix.tsv")
write_tsv(data.frame(id=keys, pseudotime=grid), "times.tsv")
write_tsv(info, "spline-fits.tsv")
writeLines(genes[order], file.path(out,"row-order.txt"))
v <- data.frame(R=R.version.string, stats=as.character(packageVersion("stats")),
                seriation=if(nzchar(method)) as.character(packageVersion("seriation")) else "unused",
                genes=length(genes), cells=length(cells), predicted_times=length(grid))
write_tsv(v, "runtime.tsv")
if(length(notes)) writeLines(notes,file.path(out,"r-warnings.txt"))
