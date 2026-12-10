# Verify all original fit slots and the exported fields against independent normal R calls.
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
suppressPackageStartupMessages(library(MendelianRandomization))
oracle <- a[2];packaged <- a[3]
options(digits=17)
read_tsv <- function(p) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE)
same <- function(x,y) {
  if(is.numeric(y)) stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-10,check.attributes=FALSE)))
  else stopifnot(identical(as.character(x),as.character(y)))
}
out <- list()
for(f in list.files(oracle,pattern="[.]rds$",full.names=TRUE)) {
  id <- tools::file_path_sans_ext(basename(f)); w <- file.path(packaged,id)
  ref <- readRDS(f); obs <- readRDS(file.path(w,"original-fit.rds"))
  stopifnot(identical(class(ref),class(obs)),identical(slotNames(ref),slotNames(obs)))
  for(slot in slotNames(ref)) {
    cmp <- all.equal(methods::slot(ref,slot),methods::slot(obs,slot),tolerance=1e-10)
    if(!isTRUE(cmp)) stop(id," original-fit.rds @",slot," ",paste(cmp,collapse=" "))
  }
  e <- read_tsv(file.path(w,"estimates.tsv")); m <- read_tsv(file.path(w,"model.tsv"))
  eg <- startsWith(id,"egger");op <- strsplit(id,"_",fixed=TRUE)[[1]][1]
  slotv <- function(k) if(k %in% slotNames(ref)) methods::slot(ref,k) else NA_real_
  same(e$estimate,if(eg)c(ref@Estimate,ref@Intercept) else ref@Estimate)
  fields <- c(std_error="StdError",ci_lower="CILower",ci_upper="CIUpper",p_value="Pvalue")
  for(nm in names(fields)) {
    k <- fields[[nm]]
    target <- if(eg) c(slotv(paste0(k,".Est")),slotv(paste0(k,".Int"))) else slotv(k)
    same(e[[nm]],target)
  }
  if("Heter.Stat"%in%slotNames(ref)) {same(m$heterogeneity_q,ref@Heter.Stat[1]);same(m$heterogeneity_p,ref@Heter.Stat[2])}
  if("RSE"%in%slotNames(ref)) same(m$rse,ref@RSE)
  if("Model"%in%slotNames(ref)) same(m$model,ref@Model)
  if("Type"%in%slotNames(ref)) same(m$weighting,ref@Type)
  if("Fstat"%in%slotNames(ref)) same(m$f_stat,ref@Fstat) else stopifnot(is.na(m$f_stat))
  same(m$snps,ref@SNPs)
  if(op=="mvlasso") {
    variants<-read_tsv(file.path(w,"lasso-variants.tsv")); fit<-read_tsv(file.path(w,"lasso-fit.tsv"))
    same(variants$regularized_intercept,ref@RegIntercept);same(variants$variant_id[variants$retained],ref@ValidSNPs)
    same(fit$regularized_estimate,ref@RegEstimate);same(unique(fit$lambda),ref@Lambda);same(unique(fit$retained_count),ref@Valid)
  }
  out[[id]] <- data.frame(case=id,term=e$term,estimate=e$estimate,se=e$std_error,p=e$p_value,
                          snps=ref@SNPs,slots=length(slotNames(ref)),heterogeneity_q=m$heterogeneity_q,
                          f_stat=m$f_stat,selected=if("Valid"%in%slotNames(ref))ref@Valid else NA_integer_)
}
write.table(do.call(rbind,out),a[4],sep="\t",row.names=FALSE,quote=FALSE,na="NA")
