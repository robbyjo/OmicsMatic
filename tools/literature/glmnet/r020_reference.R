# R020 independent reference. Rscript r020_reference.R PREPARED_MODEL_DIR NEW_OUTPUT_DIR [fixed-tight]
suppressPackageStartupMessages(library(glmnet))
stopifnot(as.character(packageVersion("glmnet")) == "4.1.8")
options(digits=17)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(2,3), !dir.exists(args[2]))
dir.create(args[2])
published <- read.delim(file.path(args[1], "published.tsv"))
write_tsv <- function(x, fn) write.table(x, fn, sep="\t", quote=FALSE, row.names=FALSE)
for (region in unique(published$region)) {
  stem <- gsub("[^A-Za-z0-9]+","-",region)
  data <- read.delim(file.path(args[1],paste0(stem,".tsv")),check.names=FALSE)
  x <- as.matrix(data[,-(1:3)])
  for (mode in if (length(args)==3 && args[3]=="fixed-tight") "fixed" else c("auto","fixed")) {
    # Numeric additive design, with no explicit intercept column in x.
    # The released glmnetUtils formula gives no intercept= argument to glmnet.
    grid <- if (mode=="fixed") c(0.3,0.1,0.03,0.01) else NULL
    z <- cv.glmnet(x, data$response, foldid=data$fold, keep=TRUE, lambda=grid,
                   family="gaussian", alpha=1, standardize=TRUE, intercept=TRUE,
                   thresh=if (length(args)==3) 1e-13 else 1e-7)
    b <- as.matrix(coef(z$glmnet.fit)); l <- z$lambda
    out <- file.path(args[2],paste0(stem,"-",mode));dir.create(out)
    write_tsv(data.frame(lambda=l,cvm=z$cvm,cvsd=z$cvsd,nzero=z$nzero),file.path(out,"path.tsv"))
    write_tsv(data.frame(lambda=rep(l,each=nrow(b)),term=rownames(b),coefficient=as.vector(b)),file.path(out,"coefficients.tsv"))
    write_tsv(data.frame(sample_id=data$sample_id,fold=data$fold,lambda=rep(l,each=nrow(x)),prediction=as.vector(z$fit.preval)),file.path(out,"predictions.tsv"))
    write_tsv(data.frame(rule=c("lambda.min","lambda.1se"),lambda=c(z$lambda.min,z$lambda.1se)),file.path(out,"selection.tsv"))
  }
}
