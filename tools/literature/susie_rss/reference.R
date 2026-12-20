# SPDX-License-Identifier: GPL-3.0-or-later
# Inputs are verified by compare.py before any R code or RData is loaded.
argv <- commandArgs(TRUE)
stopifnot(length(argv)==5)
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(crayon)
  library(mixsqp)
})
options(digits=17, warn=1)
set.seed(73063)
dest <- argv[[5]]
writeLines(c(R.version.string, vapply(c("Matrix","ggplot2","crayon","mixsqp","irlba"),
  function(pkg) paste(pkg, as.character(packageVersion(pkg)), sep="="), "")),
  file.path(dest,"runtime.txt"))
save_table <- function(x, path) {
  write.table(x, path, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
}
run <- function(name, z, ld, n=10000, method="null-mle", fixed=NULL, flip=NA, signal=NA) {
  d <- file.path(dest, name)
  stopifnot(dir.create(d))
  ids <- paste0("rs", seq_along(z))
  save_table(data.frame(variant_id=ids, z=z), file.path(d,"variants.tsv"))
  colnames(ld) <- ids
  save_table(data.frame(variant_id=ids,ld,check.names=FALSE),file.path(d,"ld.tsv"))
  # Re-read exactly the serialized pair that Java sees.
  z <- read.delim(file.path(d,"variants.tsv"))$z
  ld <- as.matrix(read.delim(file.path(d,"ld.tsv"),row.names=1))
  attr(ld,"eigen") <- eigen(ld,symmetric=TRUE)
  args <- list(z=z,R=ld,r_tol=1e-8)
  if (!is.null(n)) args$n <- n
  s <- if (is.null(fixed)) do.call(estimate_s_rss,c(args,list(method=method))) else fixed
  result <- do.call(kriging_rss,c(args,list(s=s)))$conditional_dist
  stopifnot(ncol(result)==5, nrow(result)==length(z))
  names(result) <- c("z","condmean","condvar","z_std_diff","logLR")
  result$flag <- result$logLR>2 & abs(result$z)>2
  result$p <- 2*pnorm(-abs(result$z_std_diff))
  result$outlier <- result$p < .05/length(z)
  save_table(data.frame(variant_id=ids,result),file.path(d,"expected.tsv"))
  save_table(data.frame(method=if(is.null(fixed)) method else "fixed",
    n=if(is.null(n)) "not-provided" else n,s=s,flip=flip,signal=signal),
    file.path(d,"settings.tsv"))
  cat(name, length(z), s, "flagged", sum(result$flag), "outliers",sum(result$outlier), "\n")
}
example <- function(file, prefix) {
  data <- new.env(parent=emptyenv())
  load(file,envir=data)
  obj <- data$SummaryConsistency
  stopifnot(length(obj$flip_id)==1, length(obj$signal_id)==1)
  z <- obj$z
  run(paste0(prefix,"_flip"),z,obj$ldref,flip=obj$flip_id,signal=obj$signal_id)
  z[obj$flip_id] <- -z[obj$flip_id]
  run(paste0(prefix,"_corrected"),z,obj$ldref,flip=obj$flip_id,signal=obj$signal_id)
}
source(argv[1],local=TRUE)
example(argv[2],"vignette")
p <- 48
ld <- outer(1:p,1:p,function(i,j) 0.84^abs(i-j))
z <- sin(seq_len(p)/2)*2
z[11] <- 3.2
run("mle",z,ld,n=500)
run("large_n",z,ld,n=NULL)
run("pseudo",z,ld,n=500,method="null-pseudomle")
run("fullrank",z,ld,n=500,method="null-partialmle")
run("fixed",z,ld,fixed=.025)
run("above_one",z,ld,fixed=1.1)
run("missing",replace(z,3,NA),ld,n=500)
ld[1,] <- ld[2,]
ld[,1] <- ld[,2]
run("singular",z,ld,method="null-partialmle")
run("singular_zero",z,ld,fixed=0)
run("partial_gt_one",replace(z,1,-4),ld,method="null-partialmle")
ld[1,3] <- ld[3,1] <- -0.8
run("indefinite",z,ld,n=500)
# First replicate of the original N3finemapping design, in project binary layout.
f <- gzfile(argv[3],"rb")
stopifnot(rawToChar(readBin(f,"raw",8))=="JLSUSIE1")
dims <- readBin(f,"integer",2,endian="big")
stopifnot(all(dims==c(574L,1001L)))
X <- matrix(readBin(f,"double",prod(dims),endian="big"),dims[1],byrow=TRUE)
y <- readBin(f,"double",dims[1],endian="big")
close(f)
r <- drop(cor(X,y))
run("insample",r*sqrt((dims[1]-2)/(1-r^2)),cor(X),n=dims[1])
source(file.path(argv[4],"susie_utils.R"),local=TRUE)
example(file.path(argv[4],"SummaryConsistency.RData"),"historical")

# R045 uses the first estimate once and rechecks the resulting LD. Synthetic aligned data.
source(file.path(dirname(argv[1]),"../../0.12.35/R/susie_utils.R"),local=TRUE)
d <- file.path(dest,"regularize")
stopifnot(dir.create(d))
p <- 40
ids <- paste0("rs",seq_len(p))
ld <- outer(seq_len(p),seq_len(p),function(i,j) 0.9^abs(i-j))
colnames(ld) <- ids
se <- seq(.001,.04,by=.001)
beta <- se*(1.7*sin(seq_len(p)/3) + (seq_len(p)==8)*4)
save_table(data.frame(variant_id=ids,beta=beta,standard_error=se,prior_weight=1/p),
           file.path(d,"variants.tsv"))
save_table(data.frame(variant_id=ids,ld,check.names=FALSE),file.path(d,"ld.tsv"))
ld <- as.matrix(read.delim(file.path(d,"ld.tsv"),row.names=1))
summary <- read.delim(file.path(d,"variants.tsv"))
z <- summary$beta/summary$standard_error
lambda0 <- estimate_s_rss(z,ld,n=186689)
corfinal <- (1-lambda0)*ld + lambda0*diag(p)
second <- estimate_s_rss(z,corfinal,n=186689)
save_table(data.frame(variant_id=ids,corfinal,check.names=FALSE),file.path(d,"expected.tsv"))
save_table(data.frame(n=186689,s=lambda0,s_after_one_pass=second),file.path(d,"settings.tsv"))
cat("regularize",p,lambda0,second,"\n")
