# SPDX-License-Identifier: GPL-3.0-or-later
# Run only in a fresh scratch directory. See README.md for source identity and commands.
opts <- commandArgs(trailingOnly=TRUE)
stopifnot(length(opts) == 1L)
if (opts[1L] == "prepare") {
    options(scipen=999)
    set.seed(19950822)
    n <- 192L
    ids <- sample(rep(1:4, length.out=n))
    x <- sapply(seq(.17,.47,length.out=12), function(p) rbinom(n,2,p))
    x[,12] <- (x[,12]+runif(n,0,.2))/1.1
    y <- .6*x[,1]-.35*x[,12]+rnorm(n)
    y[c(19,117)] <- c(15,-12)
    x <- cbind(x,ifelse(seq_len(n)==8L,NA,x[,3]),as.numeric(ids==1),x[,4],x[,5])
    colnames(x) <- paste0("v",seq_len(ncol(x)))
    data <- data.frame(id=sprintf("s%03d",seq_len(n)), fold=ids, expression=y, x)
    variants <- data.frame(variant=colnames(x),chromosome=c(rep(1,15),2),
                           position=c(round(seq(200000,2200000,length.out=12)),1200001,1200002,2200001,1200000),
                           effect_allele="A", other_allele="G")
    stopifnot(!file.exists("variants.tsv"),!file.exists("samples.tsv"))
    write.table(variants,"variants.tsv",quote=FALSE,sep="\t",row.names=FALSE)
    write.table(data,"samples.tsv",quote=FALSE,sep="\t",row.names=FALSE)
    quit(status=0)
}

suppressPackageStartupMessages({
    library(MASS)
    library(sfsmisc)
    library(parallel)
    library(matrixStats)
})
source("cisEQTL_helper_functions.R")
d <- read.delim("samples.tsv",row.names="id")
v <- read.delim("variants.tsv")
ids <- d$fold
g <- data.frame(gencodeID="demo",chr=1,tss=1200000,end=1240000)
anno <- data.frame(SNP=v$variant,Chromosome=v$chromosome,Position=v$position)
keep <- filter_cis_pairs(g,anno,1,1e6)$pairs$demo
stopifnot(identical(keep,paste0("v",1:14)))
tested <- keep[1:12]
# Provide a preassigned split via the helper's saved-fold branch.
scratch <- tempfile()
dir.create(scratch)
fold.path <- file.path(scratch,"demo_cv_4fold_DLPFC_ids.RData")
save(ids,file=fold.path)
author <- run_rlm_analysis("demo",d["expression"],d[keep],anno,d["fold"],
                           output_dir=scratch,data_dir=scratch,cv_fold_id="demo",brain.region="DLPFC")
unlink(fold.path)
stopifnot(length(list.files(scratch,all.files=TRUE,no..=TRUE))==0L)
unlink(scratch,recursive=TRUE)
stopifnot(setequal(rownames(author),tested))
compare <- function(observed,expected) {
    stopifnot(identical(dim(observed),dim(expected)))
    stopifnot(all(is.finite(observed)),all(is.finite(expected)))
    delta <- abs(observed-expected)
    rel <- delta/pmax(abs(expected),1e-100)
    stopifnot(max(rel)<1e-10)
    c(max_abs=max(delta),max_rel=max(rel))
}
for (engine in c("released","robustbase")) {
    folder <- paste0(opts[1L],"-",engine)
    fold <- read.delim(file.path(folder,"folds.tsv"))
    combined <- read.delim(file.path(folder,"results.tsv"))
    dropped <- read.delim(file.path(folder,"excluded.tsv"))
    stopifnot(identical(combined$variant,tested),identical(fold$variant,rep(tested,each=4)),
              identical(fold$held_out,rep(1:4,length(tested))),all(fold$n_train==144),
              all(fold$test==if(engine=="released") "sfsmisc_F" else "lmrob_t"),
              setequal(dropped$variant,paste0("v",13:16)),nrow(dropped)==4)
    if (engine=="released") {
        stopifnot(identical(as.character(rownames(author[combined$variant,])),tested))
        direct <- compare(as.matrix(combined[c("meta_beta","meta_se","meta_p")]),
                          as.matrix(author[combined$variant,c("meta_beta","meta_se","meta_p")]))
        cat("released_author_helper",format(direct,digits=16),"\n")
    }
    set.seed(70892)
    # Separate direct API calls for all fold statistics, in held-out fold order.
    expected <- matrix(NA_real_,nrow(fold),5)
    for (f in 1:4) for (id in tested) {
        x <- d[d$fold!=f,]
        y <- x$expression
        dosage <- x[[id]]
        if (engine == "released") {
            fit <- MASS::rlm(y~dosage)
            ft <- sfsmisc::f.robftest(fit,var="dosage")
            stats <- c(coef(summary(fit))[2,],ft$statistic,ft$p.value)
        } else {
            fit <- robustbase::lmrob(y~dosage)
            cf <- coef(summary(fit))[2,]
            stats <- cf[c(1:3,3,4)]
        }
        stopifnot(fit$converged)
        expected[fold$held_out==f & fold$variant==id,] <- stats
    }
    delta <- compare(as.matrix(fold[c("beta","se","t","statistic","p")]),expected)
    cat(engine,"folds", format(delta,digits=16),"\n")
    iv <- t(vapply(tested,function(id) {
        idx <- fold$variant==id
        meta_effect(expected[idx,1],expected[idx,2])
    },numeric(3)))
    delta <- compare(as.matrix(combined[c("meta_beta","meta_se","meta_p")]),iv)
    cat(engine,"inverse_variance", format(delta,digits=16),"\n")
}
