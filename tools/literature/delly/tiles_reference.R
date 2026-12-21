# SPDX-License-Identifier: GPL-3.0-or-later
# Only run on the three SHA-256 checked expressions written by verify_tiles.py.
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
setwd(args[[1]])
counter <- parse("counter.R")
stopifnot(length(counter)==3L)
readtab <- function(name) read.delim(name,check.names=FALSE,colClasses="character",na.strings=NULL)
for (id in c("example","edges","hcc1395")) {
    df_sv_all <- readtab(paste0(id,".tsv"))
    df_sv_all$POS1 <- as.numeric(df_sv_all$POS1)
    df_sv_all$POS2 <- as.numeric(df_sv_all$POS2)
    regions <- readtab(paste0(id,"-queries.tsv"))
    for (i in seq_len(nrow(regions))) {
        x <- unlist(regions[i,1:3],use.names=FALSE)
        y <- unlist(regions[i,4:6],use.names=FALSE)
        eval(counter)
        stopifnot(n==as.numeric(regions$n[i]), n1==as.numeric(regions$n1[i]), n2==as.numeric(regions$n2[i]))
    }
    cat(id, nrow(regions), "\n")
}
cat(R.version.string, as.character(packageVersion("dplyr")), "\n")
