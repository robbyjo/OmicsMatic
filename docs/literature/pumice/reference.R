# SPDX-License-Identifier: GPL-3.0-or-later
# Independent oracle for the fixed synthetic design and the released validation tables.
args <- commandArgs(TRUE)
suppressPackageStartupMessages({library(dplyr); library(tibble); library(glmnet)})
createFolds <- caret::createFolds
compute <- readLines(file.path(args[1],"PUMICE.compute_weights.R"))
nested <- readLines(file.path(args[1],"PUMICE.nested_cv.R"))
run <- function(src,lo,hi) eval(parse(text=src[lo:hi]),envir=.GlobalEnv)
saveTable <- function(x,f) write.table(x,f,quote=FALSE,sep="\t",row.names=FALSE)
pumice_int_total <- read.delim("combined.tsv")
run(compute,315,315)
saveTable(pumice_int_total,"ref-selected.tsv")

geno <- read.delim("X.tsv",row.names=1,check.names=FALSE)[-1]
expression <- read.delim("Y.tsv",row.names=1,check.names=FALSE)
sample_conversion <- data.frame(sample_ID=as.character(1:60))
sample_overlap <- sample_conversion$sample_ID
names(geno) <- names(expression) <- sample_overlap
geno_bed <- data.frame(snpid=paste0("v",1:6),overlap=c(1,0,0,1,0,0))
penalties <- matrix(1,7,6,dimnames=list(paste0("penalty",1:7),geno_bed$snpid))
penalties[,1] <- penalties[,4] <- (0:6)/6
opt <- list(out=".",total_file_num=1,file_num=1,fold=5L)
run(nested,16,24)
run(nested,134,231)
cv <- list()
for (kind in c("loop","1000")) {
    opt$type <- kind
    map <- if (kind=="loop") data.frame(region="regionA",gene="GENE1",snps="v1;v2;v3") else
        data.frame(region="regionB",gene="GENE1",snps="v1;v2;v3;v4;v5;v6")
    run(nested,439,572)
    cv[[kind]] <- read.table(filename_summ_result,header=TRUE)
}
pumice_int_total <- do.call(rbind,cv)
saveTable(pumice_int_total,"ref-cv.tsv")
run(compute,315,315)
run(compute,133,183)
run(compute,384,388)
i <- 1
geno_subset <- if (pumice_int_total$type[i]=="loop") geno[1:3,] else geno
expression_subset <- expression
run(compute,438,483)
saveTable(data.frame(weight=as.numeric(alpha.fit$beta)),"ref-beta.tsv")
saveTable(data.frame(lambda=lambda_list,mse=cvm_testing),"ref-lambda.tsv")
saveTable(data.frame(prediction=as.numeric(predict(alpha.fit,newx=t(geno_subset_all)))+as.numeric(center_y_train)),
          "ref-predictions.tsv")
