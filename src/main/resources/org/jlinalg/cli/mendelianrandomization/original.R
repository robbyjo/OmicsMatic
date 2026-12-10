# Original S4 constructors and estimators. Inputs contain mutually harmonized association effects.
a <- commandArgs(TRUE)
op <- a[1]; input <- a[2]; ld_file <- a[3]; library_dir <- a[4]; dest <- a[5]
v <- a[-seq_len(5)]
opts <- if(length(v)) setNames(as.list(v[seq(2,length(v),2)]),v[seq(1,length(v),2)]) else list()
getopt <- function(k,default=NULL) if(is.null(opts[[k]])) default else opts[[k]]
skip <- function(s){message(s);quit(save="no",status=3)}
if(nzchar(library_dir)) {
  .libPaths(c(library_dir,.libPaths()))
  if(!file.exists(file.path(library_dir,"MendelianRandomization","DESCRIPTION"))) skip("No MendelianRandomization in supplied R library")
}
if(!requireNamespace("MendelianRandomization",quietly=TRUE)) skip("MendelianRandomization or one of its dependencies could not load")
ver <- as.character(packageVersion("MendelianRandomization"))
if(!is.null(opts[["require-version"]]) && ver!=opts[["require-version"]]) skip(paste("Requested",opts[["require-version"]],"but loaded",ver))
options(digits=17)
notes <- character()
note <- function(x) notes <<- unique(c(notes,gsub("[\r\n\t]+"," ",x)))
write_tsv <- function(d,n) write.table(d,file.path(dest,n),sep="\t",quote=FALSE,row.names=FALSE,na="NA",fileEncoding="UTF-8")
read_text <- function(f) read.delim(f,check.names=FALSE,colClasses="character",na.strings=NULL,
                                    stringsAsFactors=FALSE,comment.char="",fill=FALSE,fileEncoding="UTF-8")
run <- function() {
  d <- read_text(input)
  mv <- startsWith(op,"mv")
  num <- c("beta_exposure","se_exposure","beta_outcome","se_outcome")
  required <- c("variant_id",num,if(mv) "exposure")
  if(!nrow(d) || anyDuplicated(names(d)) || !all(required %in% names(d))) stop("Missing rows or required association columns")
  for(k in num) {
    d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
    if(any(!is.finite(d[[k]]))) stop("Nonfinite ",k)
    if(startsWith(k,"se_") && any(d[[k]]<=0)) stop("Nonpositive ",k)
  }
  alleles <- c("effect_allele","other_allele")
  present <- alleles %in% names(d)
  if(any(present) && !all(present)) stop("Supply effect_allele and other_allele together")
  for(k in intersect(c("variant_id","exposure",alleles),names(d)))
    if(any(!nzchar(trimws(d[[k]])) | grepl("[[:cntrl:]]",d[[k]]))) stop("Missing or malformed ",k)
  if(all(present) && any(d$effect_allele==d$other_allele)) stop("Effect and other alleles must differ")
  ids <- unique(d$variant_id);first <- match(ids,d$variant_id)
  arg <- list(snps=ids,outcome=getopt("outcome","outcome"),by=d$beta_outcome[first],byse=d$se_outcome[first])
  if(all(present)) {arg$effect_allele<-d$effect_allele[first];arg$other_allele<-d$other_allele[first]}
  if(nzchar(ld_file)) {
    ld <- read_text(ld_file)
    if(!identical(ld[[1]],ids) || !identical(names(ld)[-1],ids)) stop("Normalized LD labels differ from instruments")
    ld <- as.matrix(ld[,-1,drop=FALSE]);storage.mode(ld) <- "double";dimnames(ld) <- list(ids,ids)
    arg$correlation <- ld
  }
  if(mv) {
    expos <- unique(d$exposure)
    if(length(expos)<2) stop("Multivariable MR needs at least two exposures")
    i <- match(d$variant_id,ids);j <- match(d$exposure,expos)
    if(anyDuplicated(data.frame(i,j)) || nrow(d)!=length(ids)*length(expos)) stop("Each variant must have one row per exposure")
    if(!all(d$beta_outcome==arg$by[i]) || !all(d$se_outcome==arg$byse[i])) stop("Outcome effects or standard errors differ across exposures")
    if(all(present) && (!all(d$effect_allele==arg$effect_allele[i]) || !all(d$other_allele==arg$other_allele[i]))) stop("Effect alleles differ across exposures")
    as_matrix <- function(values) {
      mat <- matrix(NA_real_,length(ids),length(expos),dimnames=list(ids,expos))
      mat[cbind(i,j)] <- values
      mat
    }
    arg$exposure<-expos;arg$bx<-as_matrix(d$beta_exposure);arg$bxse<-as_matrix(d$se_exposure)
    obj <- do.call(MendelianRandomization::mr_mvinput,arg)
  } else {
    if(anyDuplicated(d$variant_id)) stop("Duplicate variant ID")
    arg$exposure <- getopt("exposure","exposure")
    arg$bx <- d$beta_exposure;arg$bxse <- d$se_exposure
    obj <- do.call(MendelianRandomization::mr_input,arg)
  }
  alpha <- as.numeric(getopt("alpha","0.05"))
  pars <- list(object=obj,distribution=getopt("distribution","normal"),alpha=alpha)
  if(op %in% c("ivw-original","mvivw-original")) pars$model <- getopt("model","default")
  if(op %in% c("ivw-original","egger-original")) pars$correl <- nzchar(ld_file)
  if(op=="median-original") {
    pars$weighting <- getopt("weighting","weighted")
    pars$seed<-as.integer(getopt("seed","314159265"));pars$iterations<-as.integer(getopt("iterations","10000"))
  }
  if(op=="mvlasso-original") {
    pars$orientate <- as.integer(getopt("orientate","1"))
    if(pars$orientate>length(arg$exposure)) stop("orientate exceeds the number of exposures")
    if(!is.null(opts$lambda)) pars$lambda<-as.numeric(opts$lambda)
  }
  fun <- switch(op,"ivw-original"=MendelianRandomization::mr_ivw,"egger-original"=MendelianRandomization::mr_egger,
                "median-original"=MendelianRandomization::mr_median,"mvivw-original"=MendelianRandomization::mr_mvivw,
                "mvlasso-original"=MendelianRandomization::mr_mvlasso)
  fit <- do.call(fun,pars)
  if(!isS4(fit)) stop("The upstream function returned no MR estimate object. Inspect its diagnostic above")
  value <- function(name,fallback=NA_real_) if(name %in% methods::slotNames(fit)) methods::slot(fit,name) else fallback
  result <- function(term,est,se,lo,hi,pvalue) data.frame(term=term,estimate=est,std_error=se,ci_lower=lo,ci_upper=hi,p_value=pvalue)
  if(op=="egger-original") {
    estimates <- rbind(result(arg$exposure,fit@Estimate,fit@StdError.Est,fit@CILower.Est,fit@CIUpper.Est,fit@Pvalue.Est),
                       result("(intercept)",fit@Intercept,fit@StdError.Int,fit@CILower.Int,fit@CIUpper.Int,fit@Pvalue.Int))
  } else estimates <- result(arg$exposure,fit@Estimate,fit@StdError,fit@CILower,fit@CIUpper,fit@Pvalue)
  write_tsv(estimates,"estimates.tsv")
  q <- value("Heter.Stat",c(NA_real_,NA_real_))
  model <- data.frame(method=sub("-original","",op),model=value("Model",NA_character_),distribution=pars$distribution,
      alpha=alpha,snps=value("SNPs"),signed_ld=nzchar(ld_file),rse=value("RSE"),heterogeneity_q=q[1],
      heterogeneity_p=q[2],f_stat=value("Fstat"),weighting=value("Type",NA_character_))
  write_tsv(model,"model.tsv")
  if(op=="mvlasso-original") {
    write_tsv(data.frame(variant_id=ids,regularized_intercept=as.numeric(fit@RegIntercept),
                         retained=ids %in% fit@ValidSNPs),"lasso-variants.tsv")
    write_tsv(data.frame(exposure=arg$exposure,regularized_estimate=as.numeric(fit@RegEstimate),
                         lambda=fit@Lambda,retained_count=fit@Valid),"lasso-fit.tsv")
  }
  if(any(!is.finite(as.matrix(estimates[,-1,drop=FALSE])))) note("An original estimate, uncertainty, interval or P-value is nonfinite. Interpret only finite, identifiable quantities; inspect original-fit.rds.")
  if(!any(is.finite(estimates$estimate))) note("No finite effect estimate was returned. This fit cannot support a scientific result.")
  if(length(ids)==1 && op=="ivw-original") note("One instrument supplies a ratio estimate. Heterogeneity and between-instrument sensitivity are not identifiable.")
  if(!ver %in% c("0.7.0","0.9.0","0.10.0")) note(paste("Unqualified original package release",ver))
  saveRDS(obj,file.path(dest,"original-input.rds"));saveRDS(fit,file.path(dest,"original-fit.rds"))
  write_tsv(data.frame(component=c("R","MendelianRandomization"),version=c(as.character(getRversion()),ver),
                       location=c(R.home(),find.package("MendelianRandomization"))),"runtime.tsv")
}
withCallingHandlers(run(),warning=function(w){note(conditionMessage(w));invokeRestart("muffleWarning")})
if(length(notes)) writeLines(notes,file.path(dest,"upstream-warnings.txt"))
