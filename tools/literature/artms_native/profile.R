# SPDX-License-Identifier: GPL-3.0-or-later
# Check two technical-control optimizers by profiling the dense marginal covariance.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,!file.exists(args[3L]))
read <- function(name) read.delim(file.path(args[1L],name),quote="",comment.char="",check.names=FALSE)
runs <- read("protein-runs.tsv")
by_protein <- split(runs,runs$Protein)
models <- read("models.tsv")
result <- read.delim(args[2L])
# Dense restricted likelihood for different local optima.
assess <- function(protein) {
  d <- by_protein[[protein]]
  X <- model.matrix(~0+GROUP,d)
  Z <- model.matrix(~0+SUBJECT,d)
  y <- d$LogIntensities
  f <- function(x) {
    V <- diag(nrow(X)) + expm1(x)*tcrossprod(Z)
    B <- solve(V,X)
    G <- crossprod(X,B)
    beta <- solve(G,crossprod(B,y))
    e <- y-X%*%beta
    df <- nrow(X)-ncol(X)
    logdet <- function(m) as.numeric(determinant(m,logarithm=TRUE)$modulus)
    logdet(V)+logdet(G)+df*log(drop(crossprod(e,solve(V,e)))/df)
  }
  grid <- seq(0,12,by=.01)
  obj <- vapply(grid,f,numeric(1))
  candidates <- which(diff(sign(diff(obj)))==2L)+1L
  idx <- match(protein,result$Protein)
  ours <- models[models$Protein==protein,]
  x1 <- log1p(as.numeric(ours$SubjectVariance)/as.numeric(ours$ResidualVariance))
  x2 <- log1p(result$subject[idx]/result$residual[idx])
  best <- min(c(f(0),sapply(candidates,function(i)
       optimize(f,grid[c(i-1L,i+1L)],tol=1e-10)$objective)))
  data.frame(Protein=protein,dense_best=best,at_zero=f(0),at_native=f(x1),at_lme4=f(x2))
}
audit <- do.call(rbind,lapply(c("P38164","Q04213"),assess))
stopifnot(all(is.finite(audit$dense_best)),all(abs(audit$dense_best-audit$at_native)<1e-9))
write.table(audit,args[3L],row.names=FALSE,quote=FALSE,sep="\t")
