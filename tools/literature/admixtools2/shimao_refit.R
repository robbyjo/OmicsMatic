#!/usr/bin/env Rscript
# Refits on a fixed figure topology separate differences in input f2 from stochastic graph search.
suppressPackageStartupMessages(library(admixtools))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
blocks <- readRDS(args[1])
if (file.exists(args[3])) stop("Select a new output directory")
dir.create(args[3])
bounds <- data.frame(pop=c("Mbuti","Tianyuan","sEastAsia_EN","Ust-Ishim"),min=0,max=0)
targets <- c(115.20,44.64,31.19,24.10)
summaries <- list()
for (i in seq_along(targets)) {
    panel <- paste0("S9",letters[i])
    graph <- read.delim(file.path(args[2],paste0(panel,".tsv")),stringsAsFactors=FALSE)
    g <- igraph::graph_from_data_frame(graph,directed=TRUE)
    stopifnot(igraph::is_dag(g), sum(igraph::degree(g,mode="in")>1)==i-1,
              setequal(igraph::V(g)$name[igraph::degree(g,mode="out")==0],dimnames(blocks)[[1]]),
              satisfies_numadmix(g,bounds))
    set.seed(71900L+i)
    fit <- qpgraph(blocks, graph, numstart=10, seed=71900L+i, return_fstats=TRUE)
    saveRDS(fit,file.path(args[3],paste0(panel,"-fit.rds")))
    write.table(fit$edges,file.path(args[3],paste0(panel,"-edges.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    write.table(summarize_numadmix(g),file.path(args[3],paste0(panel,"-depth.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    summaries[[i]] <- data.frame(panel=panel, mixtures=i-1, seed=71900L+i, published_score=targets[i],
                                 fitted_score=fit$score, worst_residual=max(abs(fit$f4$z)))
}
write.table(do.call(rbind,summaries),file.path(args[3],"fits.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
