# SPDX-License-Identifier: GPL-3.0-or-later
# Run only the two named author functions on generated, independent simulated observations.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages({
  library(rcompanion)
  library(broom)
  library(dplyr)
  library(mgsub)
  library(purrr)
  library(metafor)
  library(metap)
})
select_function <- function(path, name) {
  ast <- parse(path, encoding="UTF-8")
  matches <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
                        identical(x[[2]],as.name(name)), as.list(ast))
  stopifnot(length(matches)==1L, identical(matches[[1]][[3]][[1]],as.name("function")))
  eval(matches[[1]], envir=.GlobalEnv)
}
select_function(args[1],"analyze_gene")
select_function(args[2],"perform_meta_analysis")
stopifnot(packageVersion("metap")=="1.12", packageVersion("metafor")=="4.8.0")
packages <- c("limma","metafor","metap","mgsub","broom","dplyr","purrr","rcompanion")
options(digits=16, warn=1)
write_tsv <- function(x, file) write.table(x,paste0(file,".tsv"),sep="\t",quote=FALSE,
                                           row.names=FALSE,na=".")
write_tsv(data.frame(package=c("R",packages), version=c(as.character(getRversion()),
                     sapply(packages,function(x) as.character(packageVersion(x))))),"versions")
set.seed(13519)
tissue <- "dlpfc"
labels <- c(C="CIS",E="EpiXcan",M="MODULE",I="INGENE")
split_mode <- function(x) strsplit(x,"")[[1]]
mode_list <- c("C","E","M","I","CM","CI","EM","EI","MI","CMI","EMI")
genes <- list(dlpfc=data.frame(gene=paste0("ENSG",seq_along(mode_list)),model=mode_list))
model <- list()
weights <- list()
# Separate training design for each actual multimodal combination, including fallback subsets.
for (g in seq_along(mode_list)) {
  gene <- genes[[tissue]]$gene[g]
  mm <- mode_list[g]
  for (mode in mode_list) {
    cols <- split_mode(mode)
    if (length(cols)<2 || !all(cols %in% split_mode(mm))) next
    training <- as.data.frame(matrix(rnorm(120*length(cols)),120))
    names(training) <- paste0(labels[cols],".",gene)
    training$expr <- 0.2 + as.vector(as.matrix(training) %*% c(C=0.7,E=-0.6,M=-0.45,I=0.35)[cols]) +
        rnorm(120, sd=0.2)
    fit <- lm(expr ~ ., training)
    model[[mm]][[paste0("model.",mode)]][[gene]] <- fit
    row <- data.frame(tissue,gene,model=mode,intercept=coef(fit)[1],C=NA,E=NA,M=NA,I=NA)
    row[cols] <- as.list(unname(coef(fit)[-1]))
    weights[[length(weights)+1]] <- row
  }
}
write_tsv(do.call(rbind,weights),"models")
metadata <- list()
for (i in seq_len(33)) {
  n <- 54+2*i
  Sex <- rep(1:2,length.out=n)
  C1 <- rnorm(n)
  C2 <- rnorm(n)
  Dx <- 1+rbinom(n,1,plogis(-0.45+0.3*Sex-0.25*C1+0.1*C2))
  site <- sprintf("S%02d",i)
  metadata[[site]] <- data.frame(site,id=paste0("F_",seq_len(n)),Dx,Sex,C1,
                                 C2=if(i%%2) C2 else NA_real_)
}
write_tsv(do.call(rbind,metadata),"samples")

inputs <- list()
sites <- list()
meta <- list()
for (g in seq_along(mode_list)) {
  refs <- list()
  gene <- genes[[tissue]]$gene[g]
  mm <- mode_list[g]
  nsites <- c(33,32,31,1,4,4,4,4,4,33,33)[g]
  for (i in seq_len(nsites)) {
    site <- names(metadata)[i]
    frame <- metadata[[site]]
    n <- nrow(frame)
    df <- data.frame(FID="F",IID=seq_len(n),frame[c("Dx","Sex","C1")])
    if (i%%2) df$C2 <- frame$C2
    active <- split_mode(mm)
    if (length(active)>1 && i%%4==0) active <- active[-1]
    if (length(active)>1 && i%%5==0) active <- active[1]
    block <- data.frame(tissue,gene,site,id=frame$id,C=NA,E=NA,M=NA,I=NA)
    predictions <- list()
    for (letter in split_mode(mm)) {
      delta <- if (g==2) (-1)^i*0.85 else 0.13
      if (letter %in% active) block[[letter]] <- rnorm(n) + 0.2*frame$C1 + (frame$Dx-1)*delta
      pred <- data.frame(IID=frame$id)
      pred[[gene]] <- block[[letter]]
      predictions[[letter]] <- pred[sample(n),,drop=FALSE]
    }
    inputs[[length(inputs)+1]] <- block[sample(n),]
    fit <- analyze_gene(gene,tissue,df,ncol(df),predictions,model)
    refs[[site]] <- fit
    linear <- fit$gene_df_linear[2,]
    logistic <- fit$gene_df_logistic[2,]
    lrt <- -diff(fit$df_stats_logistic$deviance)
    sites[[length(sites)+1]] <- data.frame(tissue,gene,site,model=fit$predictors,n,
        df=fit$df_stats_linear$df.residual[2],linear_beta=linear$estimate,
        linear_se=linear$std.error,linear_p=linear$p.value,beta=logistic$estimate,
        se=logistic$std.error,wald_p=logistic$p.value,lrt=lrt,lrt_p=fit$anova_p_logistic,
        pseudo_r2=fit$pseudoR)
  }
  z <- perform_meta_analysis(refs)
  meta[[g]] <- data.frame(tissue,gene,sites=nsites,n=sum(z$n_size),
      stouffer_sites=nsites,stouffer_p=z$meta_p_stouffer,beta=z$meta_logistic_beta,
      se=z$meta_logistic_se,wald_p=z$meta_logistic_p,q_p=z$meta_logistic_QEp,
      linear_fisher_z=z$meta_linear_beta,linear_se=z$meta_linear_se,
      linear_p=z$meta_linear_p,linear_q_p=z$meta_linear_QEp,
      screen=if (nsites<32) "TOO_FEW_SITES" else if (z$meta_logistic_QEp<=0.001) "HETEROGENEOUS" else "PASS")
}
write_tsv(do.call(rbind,inputs),"predictions")
write_tsv(do.call(rbind,sites),"sites")
write_tsv(do.call(rbind,meta),"meta")
