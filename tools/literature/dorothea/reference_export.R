#!/usr/bin/env Rscript
# Export the two original human R data objects in their stored row order.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript reference_export.R INPUT_DIR OUTPUT_DIR")
for (context in c("human-global", "human-pancancer")) {
    name <- if (context == "human-global") "dorothea_hs" else "dorothea_hs_pancancer"
    env <- new.env(parent = emptyenv())
    loaded <- load(file.path(args[1], paste0(name, ".rda")), envir = env)
    stopifnot(identical(loaded, name))
    x <- as.data.frame(env[[name]])
    stopifnot(identical(names(x), c("tf", "confidence", "target", "mor")),
              !anyNA(x), all(nzchar(x$tf)), all(nzchar(x$target)),
              all(x$confidence %in% LETTERS[1:5]), all(x$mor %in% c(-1, 1)),
              anyDuplicated(x[c("tf", "target")]) == 0L)
    path <- file.path(args[2], paste0(context, ".tsv"))
    if (file.exists(path)) stop("Output already exists: ", path)
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
}
