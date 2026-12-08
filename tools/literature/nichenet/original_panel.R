# Derive expressed candidates from the complete official human model and the measured healthy donor.
d <- normalizePath(commandArgs(TRUE)[1]); refs <- file.path(d,"refs"); inp <- file.path(d,"input")
prior <- readRDS(file.path(refs,"ligand_target_matrix_nsga2r_final.rds"))
lr <- readRDS(file.path(refs,"lr_network_human_21122021.rds"))
w <- readRDS(file.path(refs,"weighted_networks_nsga2r_final.rds"))$lr_sig
stopifnot(is.matrix(prior),!anyDuplicated(rownames(prior)),!anyDuplicated(colnames(prior)))
options(digits=17)
write_scores <- function(data,path){
    con <- gzfile(path,"wt");on.exit(close(con));writeLines(paste(c("target",colnames(data)),collapse="\t"),con)
    for(i in seq_len(nrow(data)))writeLines(paste(c(rownames(data)[i],sprintf("%.17g",data[i,])),collapse="\t"),con)
}
all_ligands <- c()
for(key in c("monocytes","t-cells")){
    path <- file.path(inp,key)
    g <- scan(file.path(path,"geneset.txt"),what="",quiet=TRUE); r <- scan(file.path(path,"background.txt"),what="",quiet=TRUE)
    s <- scan(file.path(path,"sender-expressed.txt"),what="",quiet=TRUE)
    recipients <- intersect(r,lr$to)
    candidates <- unique(lr$from[lr$from %in% s & lr$to %in% recipients & lr$from %in% colnames(prior)])
    writeLines(candidates,file.path(path,"ligands.txt"));writeLines(recipients,file.path(path,"receptors.txt"))
    writeLines(intersect(r,rownames(prior)),file.path(path,"model-background.txt"))
    writeLines(intersect(g,rownames(prior)),file.path(path,"model-geneset.txt"))
    all_ligands <- union(all_ligands,candidates)
}
write_scores(prior[,all_ligands,drop=FALSE],file.path(inp,"model.tsv.gz"))
write.table(unique(lr[,c("from","to")]),file.path(inp,"lr.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
ww <- w[w$from %in% all_ligands & w$to %in% lr$to,c("from","to","weight")]
ww$weight <- sprintf("%.17g",ww$weight)
write.table(ww,file.path(inp,"weighted-lr.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
writeLines(paste(nrow(prior),ncol(prior),length(all_ligands),sep="\t"),file.path(inp,"model-dimensions.tsv"))
