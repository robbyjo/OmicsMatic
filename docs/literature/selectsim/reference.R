args <- commandArgs(TRUE)
dir.create(args[1],showWarnings=FALSE)
setwd(args[1])
suppressPackageStartupMessages(library(SelectSim))
writeTS <- function(x,name) write.table(x,name,sep="\t",row.names=FALSE,quote=FALSE)
set.seed(508)
n <- 280
genes <- sprintf("GENE%02d",1:32)
s <- sprintf("S%03d",1:n)
make <- function(p) matrix(rbinom(n*length(genes),1,p),nrow=length(genes),dimnames=list(genes,s))
a <- make(.13)
b <- make(.06)
a[2,] <- a[1,]
b[2,] <- b[1,]
a[3,] <- a[4,] <- b[3,] <- b[4,] <- 0
a[3,1:83] <- 1
a[4,84:166] <- 1
a[32,] <- b[32,] <- 0
tm <- function(m) data.frame(sample=s,mutation=colSums(m)+1L,row.names=s)
M <- list(M=list(missense=a,truncating=b),tmb=list(missense=tm(a),truncating=tm(b)))
sc <- setNames(rep(c("Sub1","Sub2"),each=n/2),s)
ac <- setNames(rep("MUT",length(genes)),genes)
writeTS(data.frame(sample=s,t(a)),"missense.tsv")
writeTS(data.frame(sample=s,t(b)),"truncating.tsv")
writeTS(data.frame(sample=rev(s),missense_rows=rev(colSums(a)+1L),truncating_rows=rev(colSums(b)+1L)),"tmb.tsv")
writeTS(data.frame(sample=s,subtype=sc,tumor="Tumor"),"samples.tsv")
pars <- list(M=M,sample.class=sc,alteration.class=ac,n.cores=1,min.freq=round(0.001*n),n.permut=100L,lambda=0.3,save.object=FALSE,verbose=FALSE,estimate_pairwise=FALSE,maxFDR=.25,seed=42)
if(packageVersion("SelectSim")=="0.0.1.3") pars$tao <- 1 else pars$tau <- 1
fit <- do.call(SelectSim::selectX,pars)
print(fit$obj$nSim)
print(head(fit$result,2))
print(summary(fit$result$nFDR2))
writeTS(fit$result,"expected.tsv")
