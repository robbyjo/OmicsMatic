# Invoke the upstream R implementation independently of the packaged adapter.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) stop("Usage: Rscript study_original.R area|viper expression.tsv regulon.tsv NEW_DIRECTORY MIN_SIZE")
op <- args[1]
out <- args[4]
if (file.exists(out) || !(op %in% c("area","viper"))) stop("Use a supported operator and fresh output")
dir.create(out)
suppressPackageStartupMessages(library(viper))
version <- as.character(packageVersion("viper"))
if (version!="1.6.1") stop("This study comparator uses the historical GPL-2 R viper 1.6.1 release")
raw <- read.delim(args[2],check.names=FALSE,colClasses="character")
m <- as.matrix(data.frame(lapply(raw[-1],as.numeric),check.names=FALSE))
rownames(m) <- raw[[1]]
colnames(m) <- names(raw)[-1]
edges <- read.delim(args[3],check.names=FALSE,colClasses=c("character","character","character","numeric","numeric"))
if (length(unique(edges$network))!=1L || nrow(m)==0L) stop("Expected one study network and a nonempty signature")
reg <- lapply(split(edges,edges$regulator),function(z) {
  tfmode <- setNames(z$tfmode,z$target)
  list(tfmode=tfmode,likelihood=setNames(z$likelihood,z$target))
})
class(reg) <- "regulon"
write_result <- function(x,name) {
  x <- as.matrix(x)
  if (!is.null(rownames(x)) && ncol(x)==ncol(m)) colnames(x) <- colnames(m)
  if (is.null(rownames(x))) stop("Upstream did not retain regulator names")
  tab <- data.frame(regulator=rownames(x),x,check.names=FALSE)
  write.table(tab,file.path(out,name),quote=FALSE,row.names=FALSE,sep="\t")
}
options(digits=17)
if (op=="area") {
  score <- aREA(m,reg,minsize=as.integer(args[5]),cores=1,verbose=FALSE)
  write_result(score$es,"enrichment.tsv")
  write_result(score$nes,"activity.tsv")
} else {
  score <- viper(m,reg,method="none",nes=TRUE,pleiotropy=FALSE,eset.filter=FALSE,
                 minsize=as.integer(args[5]),adaptive.size=FALSE,cores=1,verbose=FALSE)
  write_result(score,"activity.tsv")
}
writeLines(version,file.path(out,"version.txt"))
