# SPDX-License-Identifier: GPL-3.0-or-later
# Independent normal-entry oracle for the two unmodified CRAN mvMAPIT packages.
args <- commandArgs(trailingOnly = TRUE)
base <- args[2]
loadNamespace("mvMAPIT")
options(digits=17)
write_tsv <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
if (args[1] == "prepare") {
    d <- mvMAPIT::simulated_data
    chosen <- c(68L,156L,469L,665L,917L,seq_len(14))
    x <- t(d$genotype[seq_len(40), chosen])
    y <- d$trait[seq_len(40),1]
    x <- rbind(x[1,,drop=FALSE],constant=rep(1,40),x[-1,,drop=FALSE])
    write_tsv(data.frame(variant=rownames(x), x, check.names=FALSE),file.path(base,"X.tsv"))
    # Join by ID in a different physical ordering to verify that Y rows are aligned correctly.
    phenotype <- data.frame(sample=colnames(x),trait=y,age_control=(seq_len(40)%%11)/11,
                            constant_trait=rep(1,40),constant_cov=rep(1,40))
    write_tsv(phenotype,file.path(base,"Y-ordered.tsv"))
    write_tsv(phenotype[c(seq(2,40,2),seq(1,39,2)),],file.path(base,"Y.tsv"))
    writeLines(c("snp_00917","constant","snp_00068","snp_00469"),file.path(base,"selected.txt"))
    writeLines("constant",file.path(base,"constant.txt"))
    quit(status=0)
}
# Deliberately call mvmapit() directly. Index mapping uses row names after excluding the source's constant rows.
x_t <- read.delim(file.path(base,"X.tsv"),row.names=1,check.names=FALSE,quote="",comment.char="")
x <- as.matrix(x_t)
y_t <- read.delim(file.path(base,args[8]),row.names=1,check.names=FALSE,quote="",comment.char="")
y <- matrix(y_t[colnames(x),args[9]],nrow=1,dimnames=list(args[9],colnames(x)))
z <- if (args[6] == "-") NULL else matrix(y_t[colnames(x),args[6]],nrow=1)
keep <- apply(x,1,var)>0
idx <- if (args[5] == "-") NULL else which(rownames(x)[keep] %in% readLines(file.path(base,args[5])))
if (length(idx)==0L && args[5]!="-") stop("No polymorphic focal SNPs")
res <- mvMAPIT::mvmapit(x,y,Z=z,threshold=as.numeric(args[7]),accuracy=as.numeric(args[10]),
                        test=args[4],cores=1,variantIndex=idx)
tab <- merge(as.data.frame(res$pvalues),as.data.frame(res$pves),by=c("id","trait"),sort=FALSE)
if (!is.null(res$vc)) tab <- merge(tab,as.data.frame(res$vc),by=c("id","trait"),sort=FALSE)
write_tsv(tab,args[3])
