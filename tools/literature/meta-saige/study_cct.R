#!/usr/bin/env Rscript
# Evaluate the exact published CCT on the deposited, adjusted mask columns.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("Arguments: original MetaSAIGE.R, reference directory, new output TSV")
original <- normalizePath(args[[1]])
source_hash <- strsplit(system2("sha256sum", shQuote(original), stdout=TRUE), " ", fixed=TRUE)[[1]][1]
stopifnot(source_hash == "44040683b19dc1e7f6f0275e76618c7a3c0efbb6334ef2046fcd84bab24f4a44")
exprs <- parse(original)
definitions <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name("CCT")), exprs)
stopifnot(length(definitions) == 1)
eval(definitions[[1]])
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
files <- sort(list.files(args[[2]], pattern="^meta_.*_all[.]txt$", full.names=TRUE))
stopifnot(length(files) == 83, !file.exists(args[[3]]))
out <- file(args[[3]], "w")
writeLines("phenotype\tCHR\tGENE\tmask_count\tupstream_recombined", out)
for (f in files) {
    table <- fread(f, colClasses=c("character", "character", "numeric", "character"), data.table=TRUE)
    stopifnot(identical(names(table), c("CHR", "GENE", "pval", "mask")))
    trait <- sub("^meta_(.*)_all[.]txt$", "\\1", basename(f))
    calc <- table[mask != "cauchy", .(mask_count=.N, p=tryCatch(suppressWarnings(CCT(pval)),
        error=function(e) {
            if (!identical(conditionMessage(e), "All p-values must be between 0 and 1!")) stop(e)
            NA_real_
        })), by=.(CHR, GENE)]
    stopifnot(nrow(calc) == nrow(table[mask=="cauchy"]))
    writeLines(paste(trait, calc$CHR, calc$GENE, calc$mask_count, sprintf("%.17g", calc$p), sep="\t"), out)
}
close(out)
