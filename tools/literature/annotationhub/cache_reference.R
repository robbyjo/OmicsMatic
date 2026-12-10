# Independent BiocFileCache reference using public R methods.
# Usage: Rscript cache_reference.R CACHE EMPTY_OUTPUT [LOCAL_REFERENCE]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
cache_dir <- args[1]
out <- args[2]
stopifnot(!file.exists(out), dir.create(out, recursive = TRUE))
suppressPackageStartupMessages(library(BiocFileCache))
if (length(args) == 3) {
    stopifnot(!file.exists(cache_dir), file.exists(args[3]))
    resource <- normalizePath(args[3], mustWork = TRUE)
    bfc <- BiocFileCache(cache_dir, ask = FALSE)
    managed <- bfcadd(bfc, "human reference", fpath = resource, action = "copy")
    external <- bfcadd(bfc, "human reference", fpath = resource, action = "asis")
    reserved <- bfcnew(bfc, "reserved output", rtype = "relative")
    web <- bfcadd(bfc, "published annotation", fpath = "https://bioconductor.org/packages/AnnotationHub",
                  rtype = "web", download = FALSE)
    stopifnot(file.exists(managed), file.exists(external), !file.exists(reserved), !file.exists(web))
} else {
    stopifnot(file.exists(file.path(cache_dir, "BiocFileCache.sqlite")))
    bfc <- BiocFileCache(cache_dir, ask = FALSE)
}
info <- as.data.frame(bfcinfo(bfc), stringsAsFactors = FALSE)
stopifnot(nrow(info) > 0, !anyDuplicated(info$rid))
paths <- bfcpath(bfc, rids = info$rid)
stopifnot(identical(as.character(paths), as.character(info$rpath)))
result <- info[, c("rid", "rname", "rtype", "fpath", "rpath"), drop = FALSE]
result$local_exists <- ifelse(file.exists(result$rpath), "true", "false")
write.table(result, file.path(out, "all.tsv"), sep = "\t", row.names = FALSE, quote = TRUE, na = "")
selected <- unique(c(tail(info$rid, 1), head(info$rid, 1)))
writeLines(c(selected, selected[1]), file.path(out, "ids.txt"))
picked <- bfcpath(bfc, rids = c(selected, selected[1]))
stopifnot(identical(names(picked), result$rid[result$rid %in% selected]))
write.table(result[match(names(picked), result$rid), ], file.path(out, "selected.tsv"),
            sep = "\t", row.names = FALSE, quote = TRUE, na = "")
writeLines(c(paste("R", getRversion()), paste("BiocFileCache", packageVersion("BiocFileCache"))),
           file.path(out, "versions.txt"))
