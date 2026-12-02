# Independent reference invocations for the public simulated phenotype qualification.
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
suppressPackageStartupMessages(library(softImpute))
raw <- read.csv(a[2],colClasses="character",check.names=FALSE,na.strings=character())
x <- vapply(raw[-1],as.numeric,numeric(nrow(raw)))
rownames(x) <- raw[[1]]
mode <- a[3]
options(digits=17,warn=1)
set.seed(1234)
mask <- "none"
if (mode %in% c("mdd","copy","random")) {
  x <- scale(x)
  orig <- x
  if (mode!="mdd") {
    f <- 0.05
    eligible <- which(colMeans(is.na(x)) > .01)
    n <- nrow(x)
    if (mode=="copy") {
      total <- sum(!is.na(x[,eligible]))
      while (sum(!is.na(x[,eligible])) > total*(1-f)) {
        rows <- sample(n,100)
        x[rows,eligible] <- x[rows,eligible]+0*x[sample(n,100),eligible]
      }
    } else x[,eligible] <- x[,eligible]+sample(c(NA,0),prob=c(f,1-f),n*length(eligible),rep=TRUE)
  }
  source(a[4])
  fit <- my_softImpute(x,lambda.len=if(mode=="mdd")100 else 8,nfolds=10,verbose=FALSE,return_udv=TRUE)
  pred <- fit$Y
  lam <- fit$lambda
  curve <- data.frame(lambda=fit$lamseq,loss=fit$loss)
  indices <- which(is.na(x) & !is.na(orig),arr.ind=TRUE)
  mask <- data.frame(participant=rownames(x)[indices[,1]],trait=colnames(x)[indices[,2]],truth=orig[indices],prediction=pred[indices])
} else if (mode %in% c("cv5","cv10","cv5scaled")) {
  nf <- if (mode=="cv10")10L else 5L
  obs <- which(!is.na(x))
  assignments <- sample(rep_len(1:nf,length(obs)))
  coords <- arrayInd(obs,dim(x))
  write.csv(data.frame(participant=rownames(x)[coords[,1]],trait=colnames(x)[coords[,2]],fold=assignments),
            "folds.csv",row.names=FALSE)
  grid <- c(0.5,2,8,108)
  fold_errors <- lapply(1:nf,function(f) {
    held <- obs[assignments==f]
    masked <- x
    masked[held] <- NA
    standardized <- mode=="cv5scaled"
    if (standardized) {
      masked <- scale(masked)
      write.csv(data.frame(trait=colnames(masked),center=attr(masked,"scaled:center"),scale=attr(masked,"scaled:scale")),
                paste0("scale-",f,".csv"),row.names=FALSE)
    }
    vapply(grid,function(l) {
      s <- softImpute(masked,rank.max=3,lambda=l,type="als",thresh=1e-5,maxit=100)
      pred <- complete(masked,s)
      if (standardized) pred <- sweep(sweep(pred,2,attr(masked,"scaled:scale"),"*"),2,attr(masked,"scaled:center"),"+")
      sum((x[held]-pred[held])^2)
    },numeric(1))
  })
  loss <- Reduce("+",fold_errors)/length(obs)
  write.csv(data.frame(lambda=rep(grid,nf),fold=rep(seq_len(nf),each=length(grid)),
                       heldout=rep(tabulate(assignments,nf),each=length(grid)),sse=unlist(fold_errors)),
            "fold-loss.csv",row.names=FALSE)
  lam <- grid[which.min(loss)]
  curve <- data.frame(lambda=grid,loss=loss)
  if (mode=="cv5scaled") x <- scale(x)
  fit <- softImpute(x,rank.max=3,lambda=lam,type="als",thresh=1e-5,maxit=100)
  pred <- complete(x,fit)
} else {
  standardized <- a[5]=="true"
  if (standardized) x <- scale(x)
  lam <- as.numeric(a[6])
  fit <- softImpute(x,rank.max=as.integer(a[7]),lambda=lam,type=mode,maxit=as.integer(a[8]),thresh=as.numeric(a[9]))
  pred <- complete(x,fit)
  curve <- NULL
}
stopifnot(all(is.finite(pred)))
write.csv(data.frame(participant=rownames(x),pred,check.names=FALSE),"completed.csv",row.names=FALSE)
write.csv(data.frame(d=fit$d),"d.csv",row.names=FALSE)
write.csv(as.matrix(fit$u),"u.csv",row.names=FALSE)
write.csv(as.matrix(fit$v),"v.csv",row.names=FALSE)
writeLines(format(lam,digits=17),"lambda.txt")
if (!is.null(curve)) write.csv(curve,"cv.csv",row.names=FALSE)
if (!is.character(mask)) write.csv(mask,"heldout.csv",row.names=FALSE)
