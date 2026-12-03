# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==6)
xml <- args[1]
specimen <- args[2]
tube <- args[3]
scatter <- args[4]
out <- args[5]
expected <- args[6]
if (!requireNamespace("CytoML", quietly=TRUE) ||
    as.character(utils::packageVersion("CytoML")) != "2.22.0" ||
    !requireNamespace("flowWorkspace", quietly=TRUE)) {
    writeLines("Provide Rscript from an environment containing CytoML 2.22.0 and flowWorkspace.", file.path(out,"skip.txt"))
    quit(status=0)
}
suppressPackageStartupMessages({library(CytoML); library(flowWorkspace)})
ws <- open_diva_xml(xml)
samples <- diva_get_samples(ws)
within_specimen <- samples[samples$specimen==specimen,,drop=FALSE]
selected <- which(within_specimen$tube==tube)
stopifnot(length(selected)==1L, within_specimen$name[selected]==expected)
swap <- if (scatter=="recorded") FALSE else list(`FSC-H`="FSC-W", `SSC-H`="SSC-W")
gs <- diva_to_gatingset(ws, name=specimen, subset=selected, path=getwd(), worksheet="normal", swap_cols=swap)
stopifnot(length(gs)==1L)
gh <- gs[[1]]
nodes <- gs_get_pop_paths(gs,path="full")
stopifnot(sum(nodes=="root")==1L)
n <- length(gh_pop_get_indices(gh,"root"))
population <- function(name) {
    if (name=="root") return("All Events")
    stopifnot(startsWith(name,"/"))
    paste(c("All Events",strsplit(substring(name,2),"/",fixed=TRUE)[[1]]),collapse="\\")
}
con <- file(file.path(out,"membership.tsv"), "wt")
writeLines("population\tevent_index",con)
counts <- numeric(length(nodes))
for (i in seq_along(nodes)) {
    idx <- gh_pop_get_indices(gh,nodes[i])
    stopifnot(is.logical(idx),length(idx)==n,!anyNA(idx))
    ids <- which(idx)
    counts[i] <- length(ids)
    if (length(ids)) writeLines(paste(population(nodes[i]),ids,sep="\t"),con)
}
close(con)
write.table(data.frame(population=vapply(nodes,population,""),count=sprintf("%.0f",counts)),file.path(out,"recomputed.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c(paste("CytoML",packageVersion("CytoML")),paste("flowWorkspace",packageVersion("flowWorkspace"))),
           file.path(out,"versions.txt"))
