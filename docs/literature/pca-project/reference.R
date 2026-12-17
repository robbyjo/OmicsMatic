# Numerical comparison only. Run from verify.py in a new temporary directory.
for (pkg in c("bigstatsr","bigsnpr","bigutilsr")) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    message("SKIP3. Install the R package ", pkg, " and its dependencies for the reference check.")
    quit(status=3)
  }
}
suppressPackageStartupMessages(library(bigsnpr))
suppressPackageStartupMessages(library(bigstatsr))
options(digits=17, bigstatsr.ncores=1)
packages <- c("bigsnpr","bigstatsr","bigutilsr")
versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
writeLines(c(R.version.string, paste(packages, versions)), "runtime.txt")
file <- file.path(commandArgs(trailingOnly=TRUE)[1], "three-pops.rds")
X <- readRDS(file)
stopifnot(identical(dim(X),c(517L,4542L)), all(X %in% 0:2))
reference <- 1:400
target <- 401:517
# Keep exactly the features for which the reference scaling is defined.
means <- colMeans(X[reference,])
keep <- which(means>0 & means<2)
X <- X[,keep]
p <- ncol(X)
k <- 7L
G <- FBM.code256(nrow(X),p,code=as.numeric(0:255),init=X)
stopifnot(all(G[]==X))
obj <- big_SVD(G, fun.scaling=snp_scaleBinom(), ind.row=reference, k=k)
s <- snp_projectSelfPCA(obj,G,ind.row=target,ind.col=seq_len(p),ncores=1)
Xnew <- scale(X[target,],center=obj$center,scale=obj$scale)
s2 <- bigutilsr::pca_OADP_proj(Xnew,obj$v,obj$d)
error <- max(abs(s2$OADP_proj - s$OADP_proj))
stopifnot(error<1e-8)
weighted <- big_prodMat(G,obj$v,ind.row=target,center=obj$center,scale=obj$scale,ncores=1)
stopifnot(max(abs(weighted-s$simple_proj))<1e-8)
stopifnot(p==4542, length(obj$d)==k)
write_tsv <- function(x, name) {
  write.table(x, paste0(name,".tsv"), row.names=FALSE, quote=FALSE, sep="\t")
}
matrix_tsv <- function(x, i, names, file) {
  colnames(x) <- names
  write_tsv(data.frame(id=paste0("S",i), x, check.names=FALSE), file)
}
features <- paste0("F", keep)
axes <- paste0("PC", seq_len(k))
matrix_tsv(X[reference,],reference,features,"training")
matrix_tsv(X[target,],target,features,"target")
colnames(obj$v) <- axes
write_tsv(data.frame(feature=features, center=obj$center, scale=obj$scale, obj$v), "loadings")
ss <- sum(scale(X[reference,],center=obj$center,scale=obj$scale)^2)
write_tsv(data.frame(component=axes,singular=obj$d,proportion=obj$d^2/ss),"spectrum")
matrix_tsv(sweep(obj$u,2,obj$d,"*"), reference, axes, "reference")
norm2 <- rowSums(Xnew^2)
matrix_tsv(cbind(norm2,s$simple_proj), target, c("norm2",axes), "scores")
matrix_tsv(s$OADP_proj,target,axes,"oadp")
# Use nonorthogonal coefficients as a separate big_prodMat check.
weights <- cbind(A=obj$v[,1]+obj$v[,2], B=2*obj$v[,2]-obj$v[,3])
write_tsv(data.frame(feature=features, center=obj$center, scale=obj$scale,weights), "weights")
prod <- big_prodMat(G,weights,ind.row=target,center=obj$center,scale=obj$scale,ncores=1)
matrix_tsv(cbind(norm2,prod),target,c("norm2","A","B"),"product")
