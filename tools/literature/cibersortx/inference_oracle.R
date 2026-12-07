# Re-evaluate the published relative nu-SVR procedure independently with CRAN e1071.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("Supply the generation-restored reference directory and new output directory")
refs <- args[[1L]]
dest <- args[[2L]]
if (!dir.create(dest, recursive=TRUE)) stop("Select a new R output directory")
suppressPackageStartupMessages(library(e1071))
table <- function(f) as.matrix(read.delim(file.path(refs,f),row.names=1,check.names=FALSE))
bulk <- as.matrix(read.csv(file.path(refs,"bulk_small.csv"),row.names=1,check.names=FALSE))
write.table(data.frame(Gene=rownames(bulk),bulk,check.names=FALSE),file.path(dest,"pbmc-mixture.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
settings <- list(pbmc=list(table("signature.tsv"),bulk,FALSE),
                 pbmc_qn=list(table("signature.tsv"),bulk,TRUE),
                 breast=list(table("signature_matrix_major.txt"),table("pseudobulk_mixture_major.txt"),FALSE),
                 pure=list(table("signature_matrix_major.txt"),table("pure_cell_major.txt"),FALSE))
for (name in names(settings)) {
  opts <- settings[[name]]
  x <- opts[[1]]
  y <- opts[[2]]
  shared <- sort(intersect(rownames(x),rownames(y)),method="radix")
  if (opts[[3]]) y[] <- preprocessCore::normalize.quantiles(y)
  x <- x[shared,,drop=FALSE]
  y <- y[shared,,drop=FALSE]
  x <- (x-mean(x))/sd(as.vector(x))
  predictions <- t(apply(y,2L,function(sample) {
    sample <- as.vector(scale(sample))
    models <- lapply(c(.25,.5,.75),function(nu) {
      fit <- e1071::svm(x,sample,type="nu-regression",kernel="linear",scale=FALSE,
                          nu=nu,cost=1,tolerance=.001,shrinking=TRUE)
      w <- pmax(0,drop(t(fit$coefs) %*% fit$SV))
      if (sum(w)==0) return(c(w,Correlation=NA,RMSE=Inf,Nu=nu))
      w <- w/sum(w)
      predicted <- drop(x %*% w)
      c(w,Correlation=cor(sample,predicted),RMSE=sqrt(mean((sample-predicted)^2)),Nu=nu)
    })
    models[[which.min(sapply(models,function(m) m[["RMSE"]]))]]
  }))
  colnames(predictions) <- c(colnames(x),"Correlation","RMSE","Nu")
  options(digits=17)
  write.table(data.frame(Mixture=rownames(predictions),predictions,check.names=FALSE),
              file.path(dest,paste0(name,"-reference.tsv")),row.names=FALSE,quote=FALSE,sep="\t")
}
cat("R",as.character(getRversion()),"e1071",as.character(packageVersion("e1071")),
    "preprocessCore",as.character(packageVersion("preprocessCore")),"\n")
