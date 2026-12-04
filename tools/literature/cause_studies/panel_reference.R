# Independent signed-allele harmonization, LD selection and CAUSE fit on a public EUR chr22 panel.
suppressPackageStartupMessages(library(cause))
stopifnot(as.character(packageVersion("cause"))=="1.2.0",as.character(packageVersion("loo"))=="2.4.1")
options(digits=17,warn=1)
stage <- commandArgs(TRUE)[1]
out <- function(name) file.path("reference-panel",name)
tab <- function(x,f) write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE)
if (stage == "prepare") {
    dir.create("reference-panel")
    all <- readRDS("LDL_CAD_merged.RDS")
    panel <- read.table("panel/eur.bim",stringsAsFactors=FALSE)$V2
    nuisance <- readRDS("genome_wide_pruned_vars.RDS")
    data <- all[all$snp %in% union(panel,nuisance),]
    a <- data.frame(snp=data$snp,beta_hat=data$beta_hat_1,se=data$seb1,A1=data$A1,A2=data$A2)
    b <- data.frame(snp=data$snp,beta_hat=data$beta_hat_2,se=data$seb2,A1=data$A1,A2=data$A2)
    switch_rows <- seq_len(nrow(b)) %% 3 == 1
    b[switch_rows,c("A1","A2")] <- b[switch_rows,c("A2","A1")]
    b$beta_hat[switch_rows] <- -b$beta_hat[switch_rows]
    complement <- seq_len(nrow(b)) %% 3 == 2
    for (col in c("A1","A2")) b[[col]][complement] <- chartr("ACGT","TGCA",b[[col]][complement])
    tab(a,out("exposure.tsv")); tab(b,out("outcome.tsv"))
    a <- read.delim(out("exposure.tsv")); b <- read.delim(out("outcome.tsv"))
    X <- cause::gwas_merge(a,b)
    stopifnot(nrow(X)==nrow(data))
    saveRDS(X,out("merged.rds"))
    p <- 2*pnorm(-abs(X$beta_hat_1/X$seb1))
    tab(data.frame(ID=X$snp[p<0.001],P=p[p<0.001]),out("clump.tsv"))
    writeLines(nuisance,out("nuisance.txt"))
} else if (stage == "fit") {
    X <- readRDS(out("merged.rds"))
    ids <- read.delim(out("plink.clumps"),check.names=FALSE)$ID
    stopifnot(length(ids)>=5)
    set.seed(100)
    params <- est_cause_params(X,readLines(out("nuisance.txt")))
    saveRDS(params,out("params.rds"))
    set.seed(100)
    fit <- cause(X=X,param_ests=params,variants=ids,pval_thresh=0.001,qalpha=1,qbeta=10)
    saveRDS(fit,out("fit-10.rds"))
    cat("PLINK-selected model variants:",nrow(fit$data),"\n")
} else stop("Expected prepare or fit.")
