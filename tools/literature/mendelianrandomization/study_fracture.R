# Reconstruct the reported FA-BMD Wald ratio and benchmark other estimators on S6 candidate look-ups.
args <- commandArgs(TRUE)
stopifnot(length(args)==5)
.libPaths(c(args[4],.libPaths()))
suppressPackageStartupMessages(library(MendelianRandomization))
out <- args[5]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(digits=17)
if (grepl("[.]rds$",args[1])) {
    # Reuse the same workbook cells when historical R lacks the optional spreadsheet reader.
    cache <- readRDS(args[1])
    stopifnot(identical(cache$workbook_sha256,"2870dc5668869ce6f42ea7a511e29ba8bd8c559b4273baa8795674e33231498f"))
    read_sheet <- function(i) cache$sheets[[as.character(i)]]
} else {
    read_sheet <- function(i) as.data.frame(readxl::read_excel(args[1],sheet=i,col_names=FALSE,.name_repair="minimal"))
}
write_tsv <- function(x,file) write.table(x,file.path(out,file),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
s6 <- read_sheet(6)
s19 <- read_sheet(19)
s20 <- read_sheet(20)
s21 <- read_sheet(21)
s22 <- read_sheet(22)
gwas <- read.delim(args[2],check.names=FALSE)
fa <- read.delim(args[3],check.names=FALSE)
stopifnot(!anyDuplicated(gwas$rs_id),nrow(fa)==156)
profiles <- list(FN=6:48,LS=51:88,eBMD=91:602)
checks <- list()
results <- list()
add_fit <- function(panel,method,n,fit,published,source_row) {
    e <- inherits(fit,"Egger")
    part <- function(term,b,se,lo,hi,p,ref) data.frame(panel=panel,method=method,term=term,
        snps=n,estimate=b,std_error=se,ci_lower=lo,ci_upper=hi,p_value=p,Q=if("Heter.Stat" %in% slotNames(fit))
        fit@Heter.Stat[1] else NA_real_,paper_row=source_row,paper_OR_or_intercept=ref)
    if(e) {
        tab <- rbind(part("exposure",fit@Estimate,fit@StdError.Est,fit@CILower.Est,fit@CIUpper.Est,
                         fit@Pvalue.Est,published[1]),
                     part("intercept",fit@Intercept,fit@StdError.Int,fit@CILower.Int,fit@CIUpper.Int,
                         fit@Pvalue.Int,published[2]))
    } else tab <- part("exposure",fit@Estimate,fit@StdError,fit@CILower,fit@CIUpper,fit@Pvalue,published[1])
    results[[length(results)+1L]] <<- tab
}
for (name in names(profiles)) {
    rows <- profiles[[name]]
    s <- s6[rows,]
    gt <- gwas[match(s[[2]],gwas$rs_id),]
    x <- -as.numeric(s[[8]])
    px <- as.numeric(s[[9]])
    eaf <- as.numeric(s[[7]])
    sx <- abs(x)/qnorm(px/2,lower.tail=FALSE)
    y <- log(as.numeric(s[[12]]))
    sy <- log(as.numeric(s[[14]])/as.numeric(s[[13]]))/(2*qnorm(.975))
    same <- s[[5]]==gt$effect_allele & s[[6]]==gt$other_allele
    swap <- s[[5]]==gt$other_allele & s[[6]]==gt$effect_allele
    sign <- ifelse(same,1,ifelse(swap,-1,NA))
    available <- !is.na(gt$rs_id)
    stopifnot(all((same|swap)[available]),max(abs((y-sign*gt$beta)[available]))<1e-12,
              max(abs((sy-gt$standard_error)[available]))<1e-12)
    eligible <- eaf>.01 & eaf<.99 & px<5e-8
    use <- eligible & sx>0 & is.finite(sx)
    r <- c(FN=8,LS=9,eBMD=11)[[name]]
    stopifnot(!anyDuplicated(s[[2]]))
    checks[[name]] <- data.frame(panel=name,first_row=min(rows),last_row=max(rows),candidate_rows=nrow(s),
        paper_instruments=as.integer(s20[r,3]),eligible_maf_p=sum(eligible),qualified=sum(use),
        printed_zero_exposure_p=sum(px==0),gwas_direct=sum(same,na.rm=TRUE),gwas_swapped=sum(swap,na.rm=TRUE),
        gwas_missing=sum(!available),missing_ids=paste(s[[2]][!available],collapse=","),
        max_abs_logOR_difference=max(abs((y-sign*gt$beta)[available])),
        max_abs_outcome_SE_difference=max(abs((sy-gt$standard_error)[available])))
    input <- data.frame(variant_id=s[[2]],beta_exposure=x,se_exposure=sx,beta_outcome=y,se_outcome=sy,
                        effect_allele=s[[5]],other_allele=s[[6]])[use,]
    write_tsv(input,paste0(name,".tsv"))
    obj <- mr_input(bx=input$beta_exposure,bxse=input$se_exposure,by=input$beta_outcome,byse=input$se_outcome,
                    snps=input$variant_id)
    for(model in c("fixed","random")) {
        fit <- mr_ivw(obj,model=model)
        add_fit(name,paste0("ivw-",model),nrow(input),fit,as.numeric(s20[r,7]),r)
    }
    add_fit(name,"egger",nrow(input),mr_egger(obj),as.numeric(as.character(unlist(s20[r,c(26,23)]))),r)
    for(method in c("weighted","penalized")) {
        fit <- mr_median(obj,weighting=method,seed=135L,iterations=1000L)
        column <- if(method=="weighted") 15L else 19L
        add_fit(name,paste0("median-",method),nrow(input),fit,as.numeric(s20[r,column]),r)
    }
}
lead <- fa[which.min(fa[["p-value"]]),]
fracture <- gwas[gwas$rs_id==lead$rs_number,]
stopifnot(nrow(fracture)==1,lead$rs_number=="rs7776725",lead$reference_allele==fracture$other_allele,
          lead$other_allele==fracture$effect_allele)
for (precision in c("source","rounded")) {
    bx <- if(precision=="source") lead$beta else round(lead$beta,3)
    panel <- paste0("FA-",precision)
    input <- data.frame(variant_id=fracture$rs_id,beta_exposure=bx,se_exposure=lead$se,
            beta_outcome=fracture$beta,se_outcome=fracture$standard_error,
            effect_allele=fracture$effect_allele,other_allele=fracture$other_allele)
    write_tsv(input,paste0(panel,".tsv"))
    fit <- mr_ivw(mr_input(bx=bx,bxse=lead$se,by=fracture$beta,byse=fracture$standard_error))
    stopifnot(abs(log(fit@Pvalue/as.numeric(s20[10,9])))<1e-10)
    if(precision=="rounded") stopifnot(abs(exp(fit@Estimate)-as.numeric(s20[10,7]))<1e-12)
    add_fit(panel,"ivw-default",1,fit,as.numeric(s20[10,7]),10)
}
write_tsv(do.call(rbind,checks),"candidate-coverage.tsv")
write_tsv(do.call(rbind,results),"fracture-fits.tsv")
# Recover the published heterogeneity P and the fixed/random point-estimate equality without instruments.
audit <- list()
cohort <- function(sheet,row,name,n,q,p,f,r,df) {
    value <- suppressWarnings(as.numeric(c(n,q,p,f,r,df)))
    actual <- pchisq(value[2],value[6],lower.tail=FALSE)
    data.frame(sheet,row,name,n=value[1],Q=value[2],published_Q_p=value[3],recomputed_Q_p=actual,
        df=value[6],reported_fixed_OR=value[4],reported_random_OR=value[5],
        absolute_log10_Q_p_difference=abs(log10(actual)-log10(value[3])))
}
for (row in which(!is.na(suppressWarnings(as.numeric(s20[[3]]))))) {
    n <- as.integer(s20[row,3])
    audit[[length(audit)+1L]] <- cohort(20,row,s20[row,2],n,s20[row,4],s20[row,5],s20[row,7],s20[row,11],n-1L)
}
for (row in c(10:11,14:15,19:20,23:24,28:29,32:33)) {
    mv <- row %in% c(14:15,23:24,32:33)
    main <- if(row %in% c(15,24,33)) row-1L else row
    n <- as.integer(s21[main,2])
    audit[[length(audit)+1L]] <- cohort(21,row,s21[row,1],n,s21[main,3],s21[main,4],s21[row,6],s21[row,10],n-if(mv)2L else 1L)
}
for (row in c(7:10,13:16)) {
    n <- as.integer(s22[row,4])
    audit[[length(audit)+1L]] <- cohort(22,row,s22[row,1],n,s22[row,5],s22[row,6],s22[row,8],s22[row,12],n-1L)
}
write_tsv(do.call(rbind,audit),"fracture-workbook.tsv")
