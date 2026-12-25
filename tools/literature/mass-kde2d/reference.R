# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla reference.R study.tsv NEW MASS_7.3-61.tar.gz
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, !file.exists(args[2]))
if (!requireNamespace("MASS", quietly = TRUE) || !"sha256sum" %in% getNamespaceExports("tools")) {
    message("SKIP3. Provide R with tools::sha256sum and the MASS package to run the reference.")
    quit(status = 3)
}
options(digits = 17, warn = 2)
read.archive <- function(file) {
    scratch <- tempfile()
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    local <- file.path(scratch, "MASS.tar.gz")
    stopifnot(file.copy(file, local),
              unname(tools::sha256sum(local)) ==
                  "3144c8bf579dd7b7c47c259728c27f53f53e294e7ed307da434dfd144e800a90")
    files <- c("MASS/R/hist.scott.R", "MASS/R/kde2d.R")
    utils::untar(local, files = files, exdir = scratch, tar = "internal")
    e <- new.env(parent = asNamespace("MASS"))
    for (f in files) sys.source(file.path(scratch, f), envir = e)
    stopifnot(all(c("bandwidth.nrd","kde2d") %in% ls(e)))
    e
}
engines <- list(archive = read.archive(args[3]), installed = asNamespace("MASS"))
d <- read.delim(args[1], colClasses=c("character","character","numeric","numeric"))
stopifnot(nrow(d) == 41489, !anyDuplicated(d$id), length(unique(d$hub)) == 2)
stopifnot(dir.create(args[2]))
writeLines(c(R.version.string, packageDescription("MASS")$Version), file.path(args[2],"versions.txt"))
write.values <- function(table, path) {
    strings <- lapply(table, function(x) if (is.numeric(x)) sprintf("%.17g", x) else x)
    write.table(as.data.frame(strings), path, quote = FALSE, sep = "\t", row.names = FALSE)
}
# The study leaves point lookup open. Compare both choices on identical fitted grids.
sample.grid <- function(q, x, y, assignment) {
    if (assignment == "nearest") {
        nx <- vapply(x, function(t) which.min(abs(q$x-t)), 1L)
        ny <- vapply(y, function(t) which.min(abs(q$y-t)), 1L)
        return(q$z[cbind(nx,ny)])
    }
    ix <- findInterval(x, q$x, all.inside = TRUE)
    iy <- findInterval(y, q$y, all.inside = TRUE)
    approx2 <- function(t, a, b, v, w) ifelse(t == b, w, v + (t-a)/(b-a)*(w-v))
    by.x <- function(j) approx2(x, q$x[ix], q$x[ix+1], q$z[cbind(ix,j)], q$z[cbind(ix+1,j)])
    approx2(y, q$y[iy], q$y[iy+1], by.x(iy), by.x(iy+1))
}
for (engine in names(engines)) {
    m <- engines[[engine]]
    for (hub in unique(d$hub)) {
        a <- d[d$hub == hub,]
        path <- file.path(args[2], paste0(engine, "-", hub, "-"))
        x <- a$X
        y <- a$Y
        grid <- m$kde2d(x, y, n = 100)
        write.values(data.frame(expand.grid(x=grid$x, y=grid$y), density=c(grid$z)),
                     paste0(path, "grid.tsv"))
        for (assignment in c("bilinear", "nearest")) {
            v <- sample.grid(grid, x, y, assignment)
            cut <- quantile(v, c(.15,.8), names=FALSE, type=7)
            target <- paste0(path, assignment)
            write.values(data.frame(id=a$id, density=v, display=v>=cut[1], core=v>cut[2]),
                         paste0(target, ".tsv"))
            write.values(data.frame(hx=m$bandwidth.nrd(x), hy=m$bandwidth.nrd(y),
                                    display=cut[1], core=cut[2]), paste0(target, "-summary.tsv"))
        }
    }
}
