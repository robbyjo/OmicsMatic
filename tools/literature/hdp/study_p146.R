#!/usr/bin/env Rscript
# Extract components from the original saved study chains and retain full assignments privately.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2, as.character(packageVersion("hdp"))=="0.1.5")
suppressPackageStartupMessages(library(hdp))
out <- args[2]
stopifnot(dir.create(out, mode="0700", recursive=FALSE))
e <- new.env(parent=emptyenv())
invisible(load(args[1], envir=e))
stopifnot(identical(e$worked,1:20), length(e$chlist)==20,
          all(vapply(seq_along(e$chlist),function(i) identical(e$chlist[[i]], e[[paste0('hdp_',i)]]),logical(1))))
priors <- c('SBS1','SBS5','SBS2','SBS13','SBS7a','SBS7b','SBS7c','SBS7d','SBS17a','SBS17b','SBS18','SBS38')
branches <- rownames(e$tnt)
donors <- unique(e$patients)
nodes <- c('root',paste0('frozen_',priors),'ancestor',paste0('donor_',donors),branches)
categories <- colnames(e$mut_mat_t)
stopifnot(length(nodes)==182, length(unique(nodes))==length(nodes), length(categories)==96,
          length(branches)==152, length(donors)==16, sum(e$mut_mat_t)==103301,
          length(e$chlist[[1]]@hdp@ppindex)==length(nodes))
for (chain in e$chlist) {
    stopifnot(length(chain@clust_categ_counts)==100L,chain@settings$burnin==100000,chain@settings$space==2000,
              chain@settings$cpiter==3, chain@settings$n==100, all(dim(chain@clust_dp_counts[[1]])[1]==length(nodes)))
}
saveRDS(e$chlist, file.path(out,'author-chains.rds'))
writeLines(c('category',categories), file.path(out,'categories.tsv'))
writeLines(c('node',nodes), file.path(out,'nodes.tsv'))
writeLines(c('branch',branches), file.path(out,'branches.tsv'))
obj <- hdp_extract_components(hdp_multi_chain(e$chlist),cos.merge=0.9)
saveRDS(obj,file.path(out,'direct-components.rds'))
emit <- function(mat,labels,field,name) {
    stopifnot(nrow(mat)==length(labels))
    labels <- data.frame(labels,check.names=FALSE)
    names(labels) <- field
    write.table(cbind(labels,as.data.frame(mat,check.names=FALSE)),file.path(out,name),
                sep='\t', quote=FALSE,row.names=FALSE)
}
emit(t(comp_categ_distn(obj)$mean),categories,'category','direct-spectra.tsv')
emit(comp_dp_distn(obj)$mean,nodes,'node','direct-nodes.tsv')
writeLines(sprintf('chains=%d draws=%d categories=%d nodes=%d components=%d',length(e$chlist),
                   sum(vapply(e$chlist,function(x) length(x@clust_categ_counts),integer(1))),length(categories),length(nodes),
                   nrow(comp_categ_distn(obj)$mean)),file.path(out,'direct-counts.txt'))
