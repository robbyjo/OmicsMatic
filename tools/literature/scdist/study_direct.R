# Replay the two author-specified scDist models directly on the reconstructed SCT layer.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,args[2] %in% c("sh4","sh7"))
setwd(normalizePath(args[1],mustWork=TRUE))
suppressPackageStartupMessages(library(scDist))
suppressPackageStartupMessages(library(Matrix))
stopifnot(as.character(packageVersion("scDist"))=="1.1.5")
contrast <- args[2]
expr <- readRDS(paste0(contrast,"-sct.rds"))
m <- read.delim(paste0(contrast,"-meta.tsv"),colClasses="character",check.names=FALSE)
rownames(m) <- m$cell
stopifnot(identical(colnames(expr),m$cell))
meta <- m[c("Condition","Batch","class","orig.ident")]
if(contrast=="sh7") meta[] <- lapply(meta,factor)
# The study scripts omit a seed; use one common seed for cross-engine verification.
set.seed(1)
fit <- scDist(expr,meta,fixed.effects=c("Condition","Batch"),random.effects="orig.ident",clusters="class")
d <- paste0("direct-",contrast)
dir.create(d,mode="0700",showWarnings=FALSE)
saveRDS(fit,file.path(d,"fit.rds"))
nm <- c("D.post.med","D.post.lb","D.post.ub","p.sum","p.max","D.hat","D.se","W")
summary <- data.frame(cluster=names(fit$vals))
for (f in nm) summary[[f]] <- vapply(fit$vals,function(x)as.numeric(x[[f]]),numeric(1))
options(digits=17)
write.table(summary,file.path(d,"results.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
pc <- do.call(rbind,lapply(names(fit$vals),function(cl) {
    v <- fit$vals[[cl]]
    data.frame(cluster=cl,pc=seq_along(v$beta),beta=v$beta,se=v$beta_sd,df=v$dfs)
}))
write.table(pc,file.path(d,"components.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
