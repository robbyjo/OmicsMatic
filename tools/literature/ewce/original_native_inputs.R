# Extract an authentic input matrix and independently verify its observed and randomized sums.
a <- commandArgs(TRUE)
if(length(a)!=2L) stop("Supply DIRECT_HUMAN_OUTPUT NEW_EXPORT")
src <- normalizePath(a[1]); out <- a[2]
stopifnot(dir.create(out,recursive=TRUE),packageVersion("EWCE")=="1.16.0")
ctd <- readRDS(file.path(src,"ctd.rds"))
genes <- readLines(file.path(src,"hits.txt"))
bg <- readLines(file.path(src,"background.txt"))
prepared <- EWCE::standardise_ctd(ctd=ctd,input_species="human",output_species="human",
                                  dataset="sct_data",method="homologene",verbose=FALSE)
filtered <- EWCE:::check_ewce_genelist_inputs(sct_data=prepared,hits=genes,bg=bg,genelistSpecies="human",
                 sctSpecies="human",sctSpecies_origin="human",geneSizeControl=FALSE,output_species="human",
                 min_genes=4,standardise_sct_data=FALSE,standardise_hits=FALSE,verbose=FALSE)
keep <- rownames(prepared[[1]]$mean_exp) %in% c(filtered$hits,filtered$bg)
m <- as.matrix(prepared[[1]]$specificity[keep,,drop=FALSE])
hits <- filtered$hits[filtered$hits %in% rownames(m)]
r <- readRDS(file.path(src,"ewce.rds"))
set.seed(1234)
draws <- replicate(100,sample(rownames(m),length(hits)),simplify=FALSE)
sums <- t(vapply(draws,function(x)colSums(m[x,,drop=FALSE]),numeric(ncol(m))))
delta <- max(abs(unname(sums)-unname(r$bootstrap_data)))
obs <- max(abs(colSums(m[hits,,drop=FALSE])-r$hit.cells))
stopifnot(delta<1e-12,obs<1e-12)
con <- gzfile(file.path(out,"specificity.tsv.gz"),"wt")
# Seventeen significant digits preserve parsed binary64 values across languages.
writeLines(paste(c("gene",colnames(m)),collapse="\t"),con)
for(i in seq_len(nrow(m))) writeLines(paste(c(rownames(m)[i],sprintf("%.17g",m[i,])),collapse="\t"),con)
close(con)
writeLines(hits,file.path(out,"hits.txt"))
writeLines(rownames(m),file.path(out,"background.txt"))
writeLines(vapply(draws,paste,character(1),collapse="\t"),file.path(out,"draws.tsv"))
write.table(r$results,file.path(out,"original-results.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(cbind(replicate=seq_len(nrow(sums)),sums),file.path(out,"original-bootstrap-sums.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
cat("Native inputs",nrow(m),ncol(m),"retained hits",length(hits),"original hit/net null max delta",obs,delta,"\n")
