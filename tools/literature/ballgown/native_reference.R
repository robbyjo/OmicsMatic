# Unmodified Ballgown readers and accessors on named sample directories.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
manifest <- normalizePath(args[1])
out <- args[2]
stopifnot(!file.exists(out),dir.create(out))
suppressPackageStartupMessages(library(ballgown))
Sys.setlocale("LC_COLLATE","C")
s <- read.delim(manifest, colClasses="character", check.names=FALSE, quote="")
stopifnot(identical(names(s),c("sample","directory")), !anyDuplicated(s$sample))
dirs <- vapply(s$directory,function(d) normalizePath(if (startsWith(d,"/")) d else file.path(dirname(manifest),d)),character(1))
obj <- ballgown(samples=unname(dirs),verbose=FALSE)
emit <- function(feature,measure,x) {
    colnames(x) <- s$sample
    ans <- data.frame(feature_id=rownames(x),as.data.frame(x,check.names=FALSE),check.names=FALSE)
    write.table(ans,file.path(out,paste(feature,measure,"tsv",sep=".")),sep="\t",quote=FALSE,row.names=FALSE)
}
emit("gene","FPKM",gexpr(obj))
for (m in c("FPKM","cov")) emit("transcript",m,texpr(obj,m))
for (m in c("rcount","ucount","mrcount","cov","cov_sd","mcov","mcov_sd")) emit("exon",m,eexpr(obj,m))
for (m in c("rcount","ucount","mrcount")) emit("intron",m,iexpr(obj,m))
writeLines(c(R.version.string,as.character(packageVersion("ballgown")),as.character(packageVersion("GenomicRanges"))),
           file.path(out,"versions.txt"))
