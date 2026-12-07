#!/usr/bin/env Rscript
# Independent invocation of the historical R functions for Shimao supplemental figures 8 and 9.
suppressPackageStartupMessages(library(admixtools))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3) stop("Use prepare PREFIX OUTPUT or search F2_RDS OUTPUT PHASE MIXTURES")
if (as.character(packageVersion("admixtools")) != "2.0.0") stop("Expected the 2.0.0 package")
mode <- args[[1]]
out <- args[[3]]
if (file.exists(out)) stop("Select a new output path")
if (mode == "prepare") {
    pops <- readLines(file.path(dirname(args[[2]]), "populations.txt"))
    blocks <- f2_from_geno(args[[2]], pops=pops, blgsize=0.05, maxmiss=0,
                           auto_only=TRUE, adjust_pseudohaploid=TRUE)
    if (length(dim(blocks))!=3 || !setequal(dimnames(blocks)[[1]],pops) ||
        dim(blocks)[[3]]<20 || any(!is.finite(blocks))) stop("Unexpected f2 blocks")
    saveRDS(blocks, out)
    print(dim(blocks))
} else if (mode == "search") {
    if (length(args)!=5) stop("Expected phase and mixture count")
    phase <- match.arg(args[[4]],c("free","constrained"))
    m <- as.integer(args[[5]])
    stopifnot(m %in% (if(phase=="free") 0:8 else 0:3))
    blocks <- readRDS(args[[2]])
    seed <- 71000L + m + (if(phase=="constrained") 100L else 0L)
    bounds <- if (phase=="constrained") data.frame(pop=c("Mbuti","Tianyuan","sEastAsia_EN","Ust-Ishim"),min=0,max=0) else NULL
    set.seed(seed)
    models <- find_graphs(blocks, numadmix=m, max_admix=m, outpop="Mbuti", stop_gen=100,
                          admix_constraints=bounds, verbose=TRUE)
    if (!nrow(models) || !all(c("graph","score","generation") %in% names(models))) stop("No graph results")
    dir.create(out,recursive=TRUE)
    saveRDS(models,file.path(out,"models.rds"))
    if (!is.null(bounds)) {
        valid <- vapply(models$graph,function(g) satisfies_numadmix(g,bounds),logical(1))
    } else {
        valid <- rep(TRUE,nrow(models))
    }
    if (!any(valid & is.finite(models$score))) stop("No reportable graph met the requested constraints")
    best <- which.min(ifelse(valid,models$score,Inf))
    tab <- data.frame(phase=phase, mixtures=m, seed=seed, candidates=nrow(models),
                      eligible_candidates=sum(valid), last_generation=max(models$generation),
                      best_generation=models$generation[[best]], score=models$score[[best]],
                      unrestricted_best=min(models$score[is.finite(models$score)]))
    write.table(tab,file.path(out,"summary.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
    write.table(igraph::as_data_frame(models$graph[[best]],what="edges")[,c("from","to")],file.path(out,"graph.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
    write.table(models$edges[[best]],file.path(out,"edges.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
    print(tab)
} else stop("Unknown operation")
