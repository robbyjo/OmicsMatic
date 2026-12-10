# Unmodified upstream dupRadar calls, with independent Rsubread recounts of mapped-read denominators.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
options(digits=17)
bam <- normalizePath(args[1]); gtf <- normalizePath(args[2])
strand <- as.integer(args[3]); dest <- args[4]; release <- args[5]
stopifnot(as.character(packageVersion("dupRadar")) == release)
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
setwd(dest)
d <- dupRadar::analyzeDuprates(bam=bam,gtf=gtf,paired=TRUE,stranded=strand,threads=1,tmpDir=getwd())
write.table(d,"rates.tsv",sep="\t",quote=FALSE,row.names=FALSE,na="NA")
# The unfiltered feature counts include all mapped statuses in their denominators.
getCounts <- function(multi) {
  suppressMessages(Rsubread::featureCounts(files=bam,annot.ext=gtf,isGTFAnnotationFile=TRUE,
      nthreads=1,isPairedEnd=TRUE,strandSpecific=strand,ignoreDup=FALSE,
      countMultiMappingReads=multi,tmpDir=getwd()))
}
totals <- function(x) sum(x$stat[,2])-x$stat[x$stat$Status=="Unassigned_Unmapped",2]
x <- getCounts(TRUE); y <- getCounts(FALSE)
stopifnot(identical(x$annotation$GeneID,d$ID),all(x$counts[,1]==d$allCountsMulti),
          all(y$counts[,1]==d$allCounts),all(x$annotation$Length==d$geneLength))
write.table(data.frame(mapped_multi=totals(x),mapped_unique=totals(y)),"denominators.tsv",sep="\t",quote=FALSE,row.names=FALSE)
fit <- dupRadar::duprateExpFit(d)
stopifnot(is.list(fit),!inherits(fit,"try-error"))
g <- fit$glm
write.table(data.frame(log_intercept=unname(coef(g)[1]),log_slope=unname(coef(g)[2]),
    intercept=unname(fit$intercept),slope=unname(fit$slope),deviance=g$deviance,iterations=g$iter,
    rank=g$rank,converged=g$converged,observations=nobs(g)),
    "fit.tsv",sep="\t",row.names=FALSE,quote=FALSE)
ix <- which(is.finite(d$RPK)&d$RPK>0&is.finite(d$dupRate))
stopifnot(length(ix)==length(fitted(g)))
write.table(data.frame(ID=d$ID[ix],fitted_probability=unname(fitted(g))),"fitted.tsv",sep="\t",row.names=FALSE,quote=FALSE)
write.table(data.frame(dupradar=release,rsubread=as.character(packageVersion("Rsubread")),R=as.character(getRversion())),
    "versions.tsv",sep="\t",row.names=FALSE,quote=FALSE)
