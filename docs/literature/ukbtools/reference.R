# SPDX-License-Identifier: GPL-3.0-or-later
# Evaluate the unmodified CRAN functions in their original package source file.
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))
source(args[1])
writeLines(c(R.version.string, paste("dplyr",packageVersion("dplyr")),
             paste("tidyr",packageVersion("tidyr"))), "versions.txt")
for (folder in args[-1]) {
    ids <- read.delim(file.path(folder,"samples.tsv"), colClasses="character",
                      na.strings=character(), quote="")$eid
    pairs <- read.table(file.path(folder,"pairs.txt"), header=TRUE, colClasses="character",
                        quote="", comment.char="", na.strings="NA")
    pairs$Kinship <- as.numeric(pairs$Kinship)
    cutoff <- as.numeric(readLines(file.path(folder,"cutoff.txt")))
    active <- ukb_gen_related_with_data(pairs,ids,cutoff)
    removed <- ukb_gen_samples_to_remove(pairs,ids,cutoff)
    writeLines(as.character(removed),file.path(folder,"excluded.R.txt"))
    writeLines(ids[!ids %in% removed],file.path(folder,"kept.R.txt"))
    writeLines(as.character(nrow(active)),file.path(folder,"edges.R.txt"))
}
