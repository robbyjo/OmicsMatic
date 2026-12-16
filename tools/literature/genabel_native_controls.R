# Export named complete-case masks and original fits on the published OpenMx twinData phenotype example.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
input <- normalizePath(args[1]); work <- normalizePath(args[2])
suppressPackageStartupMessages(library(GenABEL))
stopifnot(packageDescription("GenABEL")$Version=="1.8-0")
options(digits=17, scipen=30)
load(input)
stopifnot(nrow(twinData)==3808)
# First 32 source-order pairs in each of four younger, same-sex strata. Retain missing observations.
pairs <- do.call(rbind,lapply(1:4,function(z) head(twinData[twinData$zyg==z,],32)))
n <- 2*nrow(pairs)
d <- data.frame(id=paste0(rep(pairs$fam,each=2),".",1:2),age=rep(pairs$age,each=2),
                sex=rep(ifelse(pairs$zyg %in% c(1,3),"F","M"),each=2),
                bmi=c(rbind(pairs$bmi1,pairs$bmi2)),height=c(rbind(pairs$ht1,pairs$ht2)))
stopifnot(n==256,!anyDuplicated(d$id))
rownames(d) <- d$id
k <- diag(.5,n,n); ind <- seq(1,n,by=2)
k[cbind(ind,ind+1)] <- k[cbind(ind+1,ind)] <- ifelse(pairs$zyg<=2,.5,.25)
dimnames(k) <- list(d$id,d$id)
write.tab <- function(x,f) write.table(x,file=f,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.tab(d,file.path(work,"phenotypes.tsv"))
sk <- k[rev(d$id),rev(d$id)]
write.tab(data.frame(id=rownames(sk),sk,check.names=FALSE),file.path(work,"kinship.tsv"))
for (case in c("bmi-free","height-free","bmi-fixed","bmi-zero","bmi-one")) {
  folder <- file.path(work,case);dir.create(folder,showWarnings=FALSE)
  trait <- if (case=="height-free") "height" else "bmi"
  h <- switch(case,"bmi-fixed"=.35,"bmi-zero"=0,"bmi-one"=1,NULL)
  par <- list(formula=reformulate(c("age","sex"),trait),data=d,kinship.matrix=k,quiet=TRUE)
  if(!is.null(h)) par$fixh2 <- h
  set.seed(35)
  msgs <- character()
  fit <- withCallingHandlers(do.call(GenABEL::polygenic,par),warning=function(w) {
    msgs <<- c(msgs,conditionMessage(w));invokeRestart("muffleWarning")
  })
  beta <- head(fit$h2an$estimate,3)
  v <- tail(fit$h2an$estimate,1)
  write.tab(data.frame(n=sum(fit$measuredIDs),h2=fit$esth2,total_variance=v,
    genetic_variance=v*fit$esth2,environmental_variance=v*(1-fit$esth2),minimum=fit$h2an$minimum),file.path(folder,"fit.tsv"))
  write.tab(data.frame(term=c("(Intercept)","age","sexM"),estimate=beta),file.path(folder,"fixed-effects.tsv"))
  write.tab(data.frame(id=d$id,measured=fit$measuredIDs,residualY=fit$residualY,
                  pgresidualY=fit$pgresidualY,grresidualY=fit$grresidualY),file.path(folder,"residuals.tsv"))
  write.tab(data.frame(id=rownames(fit$InvSigma),fit$InvSigma,check.names=FALSE),file.path(folder,"inverse.tsv"))
  writeLines(c(paste("nlm-code",fit$h2an$code),paste("convFGLS",fit$convFGLS),
        unique(msgs)),file.path(folder,"original-warnings.txt"))
}
