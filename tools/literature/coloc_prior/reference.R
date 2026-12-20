# SPDX-License-Identifier: GPL-3.0-or-later
# All inputs, including sourced functions, are SHA-256 checked by compare.py.
suppressPackageStartupMessages({library(coloc);library(data.table)})
stopifnot(as.character(packageVersion("coloc"))=="5.2.3")
args <- commandArgs(TRUE)
src <- args[1]
dest <- args[2]
options(digits=17,warn=1)
writeLines(c(R.version.string, vapply(c("coloc","susieR","data.table"),function(p)
  paste(p,as.character(packageVersion(p)),sep="="),"")),file.path(dest,"runtime.txt"))
writeTab <- function(x,name) fwrite(x,file.path(dest,paste0(name,".tsv")),sep="\t",quote=FALSE,logical01=FALSE)
readTab <- function(name) read.delim(file.path(dest,paste0(name,".tsv")),check.names=FALSE,stringsAsFactors=FALSE)
# Preserve original function environments separately across releases.
original <- function(version) {
  e <- new.env(parent=globalenv())
  sys.source(file.path(src,paste0("sensitivity-",version,".R")),envir=e)
  e
}
old <- original("5.1.0.1")
recent <- original("6.0.3")
current <- original("5.2.3")
prior <- c(p1=1e-4,p2=1e-4,p12=1e-5)
pp <- paste0("PP.H",0:4,".abf")
evaluate <- function(e,x,rule,points=100) {
  d <- suppressMessages(e$sensitivity(x,rule=rule,npoints=points,doplot=FALSE))
  pr <- e$prior.snp2hyp(x$summary[["nsnps"]],p12=d$p12,p1=x$priors[["p1"]],p2=x$priors[["p2"]])
  cbind(d,pr)
}
formatInput <- function(name,x) {
  d <- as.data.frame(as.list(c(x$summary[c("nsnps",pp)],x$priors)),check.names=FALSE)
  names(d) <- c("nsnps",paste0("h",0:4),"p1","p2","p12")
  data.frame(comparison=name,d,check.names=FALSE)
}
s7 <- readTab("s7")
stopifnot(nrow(s7)==4506)
s7ref <- rbindlist(lapply(seq_len(nrow(s7)),function(i) {
  v <- unlist(s7[i,2:7])
  names(v) <- c("nsnps",pp)
  x <- list(summary=v,priors=prior,results=list())
  z <- evaluate(old,x,"H4 >= 0.7")
  data.frame(comparison=s7$comparison[i],z)
}))
writeTab(s7ref,"s7-ref")
rm(s7ref)
data(coloc_test_data)
examples <- list()
fit <- function(a,b,p=1e-6) {
  invisible(capture.output(answer <- suppressWarnings(suppressMessages(coloc.abf(dataset1=a,dataset2=b,p12=p)))))
  answer
}
a <- coloc_test_data$D1
b <- coloc_test_data$D2
examples[["original"]] <- fit(a,b)
a$varbeta <- a$varbeta*2
b$varbeta <- b$varbeta*2
examples[["weaker"]] <- fit(a,b)
loadGWAS <- function(label) {
  v <- read.delim(file.path(dest,paste0(label,".tsv")),comment.char="",check.names=FALSE)
  stopifnot(nrow(v)==535,all(v[[1]]==19),all(v$sebeta>0))
  list(snp=paste(v[[1]],v$pos,v$ref,v$alt,sep="_"),beta=v$beta,varbeta=v$sebeta^2,type="cc")
}
studies <- c("E4_HYPERCHOL","E4_LIPOPROT","I9_CHD","K11_CHOLELITH")
for (pair in combn(studies,2,simplify=FALSE)) {
  a <- loadGWAS(pair[1])
  b <- loadGWAS(pair[2])
  stopifnot(identical(a$snp,b$snp),!anyDuplicated(a$snp))
  examples[[paste(pair,collapse=".")]] <- fit(a,b,1e-5)
}
rule <- "H4 > 3*H3 & H0 < 0.1"
standard <- rbindlist(lapply(names(examples),function(label) {
  x <- examples[[label]]
  z <- evaluate(recent,x,rule)
  stopifnot(identical(z,evaluate(current,x,rule)),identical(z,evaluate(old,x,rule)))
  actual <- suppressMessages(coloc::sensitivity(x,rule=rule,doplot=FALSE))
  stopifnot(identical(z[,names(actual)],actual))
  data.frame(comparison=label,z)
}))
writeTab(rbindlist(Map(formatInput,names(examples),examples)),"examples")
writeTab(standard,"examples-ref")
# Keep both inputs and the set of signal pairs fixed. Re-run the original BF combination.
p <- 48
markers <- paste0("v",1:p)
bf <- function(i,m) -2+cos(1:p)+m*exp(-((1:p-i)/1.5)^2)
a <- rbind(bf(7,10),bf(31,15))
b <- rbind(bf(8,8),bf(31,17),bf(42,9))
colnames(a) <- colnames(b) <- markers
refit <- function(pr) {
  obj <- coloc.bf_bf(a,b,p1=pr[[1]],p2=pr[[2]],p12=pr[[3]],trim_by_posterior=FALSE)
  stopifnot(nrow(obj$summary)==6)
  obj
}
base <- refit(prior)
labels <- paste0("pair",seq_len(6))
pairIn <- function(i) {
  s <- unlist(as.list(base$summary[i,c("nsnps",pp),with=FALSE]))
  formatInput(labels[i],list(summary=s,priors=prior))
}
writeTab(rbindlist(lapply(seq_len(6),pairIn)),"pairs")
A <- 13550/5275301
B <- 63976/5253496
shared <- A*c(.10,.25,.50,.75)
skin <- data.frame(p1=A-shared,p2=B-shared,p12=shared)
other <- data.frame(p1=c(1e-4,2e-4,1e-4),p2=c(2e-4,1e-4,1e-4),p12=c(1e-7,5e-6,1e-5))
writeTab(other,"grid")
for (k in c("skin","other")) {
  grid <- get(k)
  targets <- rbindlist(lapply(seq_len(nrow(grid)),function(i) {
    obj <- refit(unlist(grid[i,]))
    stopifnot(identical(obj$summary$idx1,base$summary$idx1),identical(obj$summary$idx2,base$summary$idx2))
    data.frame(comparison=labels,point=i,obj$summary[,..pp],grid[rep(i,6),],
      pass=if (k=="skin") obj$summary$PP.H4.abf>.8 else obj$summary$PP.H4.abf>.5)
  }))
  writeTab(targets[order(comparison,point)],paste0(k,"-ref"))
}
