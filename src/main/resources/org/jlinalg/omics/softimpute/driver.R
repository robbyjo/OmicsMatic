# SPDX-License-Identifier: GPL-3.0-or-later
options(stringsAsFactors=FALSE, digits=17)
arguments <- commandArgs(trailingOnly=TRUE)
cfg <- setNames(arguments[seq(2,length(arguments),2)], arguments[seq(1,length(arguments),2)])
getopt <- function(name, fallback=NULL) if (name %in% names(cfg)) cfg[[name]] else fallback
lib <- getopt("library")
notes <- new.env(parent=emptyenv())
warned <- function(w) {
  msg <- conditionMessage(w)
  notes[[msg]] <- if (is.null(notes[[msg]])) 1L else notes[[msg]]+1L
  invokeRestart("muffleWarning")
}
tryCatch({
  if (!is.null(lib)) {
    if (!dir.exists(lib) || !file.exists(file.path(lib,"softImpute","DESCRIPTION"))) stop("No softImpute package in selected library")
    .libPaths(c(lib,.libPaths()))
  }
  withCallingHandlers(suppressPackageStartupMessages(library(softImpute)),warning=warned)
  if (as.character(packageVersion("softImpute"))!="1.4.3") stop("Require CRAN softImpute 1.4-3")
}, error=function(e) {
  writeLines(conditionMessage(e),"dependency.txt")
  quit(save="no",status=3)
})

write_csv <- function(x, file) write.table(x,file=file,sep=",",quote=TRUE,row.names=FALSE,na="",qmethod="double")
labelled <- function(label, values) {
  names <- colnames(values)
  x <- data.frame(label,values,check.names=FALSE)
  colnames(x) <- c(id,names)
  x
}
set.seed(as.integer(getopt("seed")))
id <- getopt("id-column")
tbl <- read.csv(getopt("input"),colClasses="character",na.strings=character(),check.names=FALSE,
                fileEncoding="UTF-8-BOM",blank.lines.skip=FALSE,fill=FALSE)
if (anyDuplicated(names(tbl)) || any(!nzchar(trimws(names(tbl)))) || !(id %in% names(tbl))) stop("Require unique named traits and the stated ID column")
ids <- tbl[[id]]
if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) stop("Participant IDs must be unique and nonblank")
traits <- names(tbl)[names(tbl)!=id]
if (length(traits)<2 || length(ids)<2) stop("Require at least two participants and two numeric traits")
mat <- vapply(tbl[traits], function(col) {
  raw <- suppressWarnings(as.numeric(col))
  if (any(col!="" & !is.finite(raw))) stop("Use finite numeric trait values or empty cells")
  raw
}, numeric(length(ids)))
dimnames(mat) <- list(ids,traits)
raw_matrix <- mat
profile <- getopt("profile")
standard <- getopt("standardize")=="true"
if (standard) {
  mat <- scale(mat)
  means <- attr(mat,"scaled:center")
  scales <- attr(mat,"scaled:scale")
  if (any(!is.finite(means)) || any(!is.finite(scales) | scales<=0)) stop("Standardized traits need finite positive sample standard deviations")
} else {
  means <- rep(0,ncol(mat))
  scales <- rep(1,ncol(mat))
}
if (profile=="mdd" && any(colMeans(is.na(mat))>.99)) stop("Study QC excludes inputs with over 99% missingness in any trait")
original <- mat
fraction <- as.numeric(getopt("mask-fraction","0"))
dir.create("candidate")
if (fraction>0) {
  selected <- which(colMeans(is.na(mat))>.01)
  if (!length(selected)) stop("No traits have over 1% missingness for outer validation")
  n <- nrow(mat)
  if (getopt("mask-mode")=="copy") {
    if (n<100) stop("Study pattern-copying requires at least 100 participants")
    observed <- sum(!is.na(mat[,selected,drop=FALSE]))
    target <- observed*(1-fraction)
    stalled <- 0
    while (observed>target) {
      dst <- sample(n,100)
      mat[dst,selected] <- mat[dst,selected,drop=FALSE] + 0*mat[sample(n,100),selected,drop=FALSE]
      current <- sum(!is.na(mat[,selected,drop=FALSE]))
      stalled <- if (current==observed) stalled+1 else 0
      if (stalled>10000) stop("Copy-masking stopped making progress")
      observed <- current
    }
  } else {
    mat[,selected] <- mat[,selected,drop=FALSE] + sample(c(NA,0),n*length(selected),replace=TRUE,prob=c(fraction,1-fraction))
  }
}
run_fit <- function() {
  if (profile=="mdd") {
    source("my_softImpute.R",local=TRUE)
    z <- my_softImpute(mat,lambda.len=as.integer(getopt("lambda-count")),nfolds=as.integer(getopt("folds")),
                       verbose=FALSE,return_udv=TRUE)
    write_csv(data.frame(lambda=z$lamseq,source_loss=z$loss),"candidate/cv.csv")
    return(list(lambda=z$lambda,fit=z,completed=z$Y))
  }
  penalties <- as.numeric(strsplit(getopt("lambdas"),",",fixed=TRUE)[[1]])
  fit <- function(x,lambda) softImpute(x,lambda=lambda,type=getopt("solver"),rank.max=as.integer(getopt("rank")),
                                      thresh=as.numeric(getopt("tolerance")),maxit=as.integer(getopt("max-iterations")))
  best <- penalties[1]
  if (profile=="cv") {
    folds <- as.integer(getopt("folds"))
    obs <- which(!is.na(mat))
    if (length(obs)<folds) stop("Fold count exceeds observed cells")
    fold <- sample(rep_len(seq_len(folds),length(obs)))
    coord <- arrayInd(obs,dim(mat))
    write_csv(data.frame(participant=ids[coord[,1]],trait=traits[coord[,2]],fold=fold),"candidate/folds.csv")
    sse <- matrix(NA_real_,length(penalties),folds)
    fold_scale <- vector("list",folds)
    for (j in seq_len(folds)) {
      keep <- obs[fold==j]
      train <- raw_matrix
      train[keep] <- NA_real_
      if (standard) {
        train <- scale(train)
        center <- attr(train,"scaled:center")
        spread <- attr(train,"scaled:scale")
        if (any(!is.finite(center)) || any(!is.finite(spread) | spread<=0))
          stop("A training fold has undefined trait scaling; inspect rare or sparsely observed traits")
        trait_index <- arrayInd(keep,dim(train))[,2]
        fold_scale[[j]] <- data.frame(fold=j,trait=traits,center=center,scale=spread)
      }
      for (i in seq_along(penalties)) {
        z <- fit(train,penalties[i])
        val <- complete(train,z)[keep]
        if (standard) val <- val*spread[trait_index]+center[trait_index]
        sse[i,j] <- sum((val-raw_matrix[keep])^2)
      }
    }
    if (standard) write_csv(do.call(rbind,fold_scale),"candidate/fold-scale.csv")
    if (any(!is.finite(sse))) stop("Nonfinite cross-validation error")
    counts <- tabulate(fold,folds)
    loss <- rowSums(sse)/sum(counts)
    best <- penalties[which.min(loss)]
    write_csv(data.frame(lambda=penalties,heldout_mse=loss),"candidate/cv.csv")
    write_csv(data.frame(lambda=rep(penalties,folds),fold=rep(seq_len(folds),each=length(penalties)),
                         heldout=rep(counts,each=length(penalties)),sse=as.vector(sse)),"candidate/fold-loss.csv")
  }
  z <- fit(mat,best)
  list(lambda=best,fit=z,completed=complete(mat,z))
}
result <- withCallingHandlers(run_fit(),warning=warned)
z <- result$fit
y <- result$completed
if (any(!is.finite(y)) || any(!is.finite(c(z$u,z$v,z$d))) || !length(z$d) || any(y[!is.na(mat)]!=mat[!is.na(mat)]))
  stop("Upstream returned incomplete factors, nonfinite cells or altered observations")
u <- as.matrix(z$u); v <- as.matrix(z$v)
if (nrow(u)!=length(ids) || nrow(v)!=length(traits) || ncol(u)!=length(z$d) || ncol(v)!=length(z$d)) stop("Unexpected factor shapes")
colnames(u) <- colnames(v) <- paste0("factor_",seq_along(z$d))
write_csv(labelled(ids,y),"candidate/completed.csv")
write_csv(labelled(ids,u),"candidate/participants.csv")
write_csv(data.frame(trait=traits,v,check.names=FALSE),"candidate/traits.csv")
write_csv(data.frame(factor=seq_along(z$d),singular_value=z$d),"candidate/singular-values.csv")
write_csv(data.frame(trait=traits,center=means,scale=scales),"candidate/scale.csv")
write_csv(data.frame(lambda=result$lambda,positive_rank=sum(z$d>0),filled=sum(is.na(mat)),
                     participants=length(ids),traits=length(traits),standardized=standard),"candidate/fit.csv")
if (fraction>0) {
  hold <- is.na(mat) & !is.na(original)
  coord <- which(hold,arr.ind=TRUE)
  if (!nrow(coord)) stop("Outer masking produced no test cells")
  write_csv(data.frame(participant=ids[coord[,1]],trait=traits[coord[,2]],truth=original[coord],prediction=y[coord]),"candidate/heldout.csv")
  score <- function(j) {
    ok <- hold[,j]
    a <- original[ok,j]; b <- y[ok,j]
    r <- if (length(a)>1 && sd(a)>0 && sd(b)>0) cor(a,b) else NA_real_
    c(n=length(a),mse=if(length(a)) mean((a-b)^2) else NA_real_,r_squared=r^2)
  }
  write_csv(data.frame(trait=traits,t(vapply(seq_along(traits),score,numeric(3)))),"candidate/heldout-metrics.csv")
}
msgs <- ls(notes,all.names=TRUE)
if (length(msgs)) writeLines(paste(vapply(msgs,function(m) notes[[m]],integer(1)),"x",msgs),"upstream-warnings.txt")
writeLines(c(R.version.string,paste("softImpute",as.character(packageVersion("softImpute"))),
             paste("Matrix",as.character(packageVersion("Matrix")))),"candidate/runtime.txt")
