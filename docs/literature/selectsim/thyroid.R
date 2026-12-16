# The caller verifies the archived RDS bytes before sending them on stdin.
a <- commandArgs(TRUE)
setwd(a[1])
suppressPackageStartupMessages(library(SelectSim))
stopifnot(as.character(packageVersion("SelectSim"))==a[3])
x <- readRDS(gzcon(file("stdin","rb")))
ids <- colnames(x$M$M$missense)
stopifnot(identical(ids,names(x$sample.class)),all(x$alteration.class=="MUT"),
          identical(ids,x$M$tmb$missense$sample),identical(ids,x$M$tmb$truncating$sample),
          all(table(x$sample.class)>30))
writeTS <- function(x,name) write.table(x,name,sep="\t",row.names=FALSE,quote=FALSE)
# Keep specimen identifiers out of files. Neither burden nor subtype order changes.
safe <- sprintf("S%04d",seq_along(ids))
dir.create("assay")
for(k in c("missense","truncating")){
  stopifnot(identical(colnames(x$M$M[[k]]),ids))
  writeTS(data.frame(sample=safe,t(x$M$M[[k]]),check.names=FALSE),paste0("assay/",k,".tsv"))
}
writeTS(data.frame(panel="published",directory="assay"),"panels.tsv")
writeTS(data.frame(sample=safe,subtype=x$sample.class,tumor="thyroid_cancer"),"samples.tsv")
writeTS(data.frame(sample=safe,missense_rows=x$M$tmb$missense$mutation,
                   truncating_rows=x$M$tmb$truncating$mutation),"tmb.tsv")
freq <- length(ids)*.001
if(a[2]!="TCGA")freq <- round(freq)
p <- list(M=x$M,sample.class=x$sample.class,alteration.class=x$alteration.class,n.cores=1,
          n.permut=1000,min.freq=freq,lambda=.3,save.object=FALSE,verbose=FALSE,
          estimate_pairwise=FALSE,maxFDR=.25,seed=42)
if(a[3]=="0.0.1.3")p$tao <- 1 else p$tau <- 1
z <- do.call(SelectSim::selectX,p)
writeTS(z$result,"direct.tsv")
