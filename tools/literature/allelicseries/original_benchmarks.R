# Direct original release benchmarks on the exact vignette draws and measured mouse data.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
src <- normalizePath(args[1],mustWork=TRUE)
refs <- normalizePath(args[2],mustWork=TRUE)
out <- args[3]
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(AllelicSeries))
stopifnot(packageVersion("AllelicSeries")==read.dcf(file.path(src,"DESCRIPTION"))[1,"Version"])
tab <- function(d,path) {
    for(j in names(d)) if(is.numeric(d[[j]])) d[[j]]<-sprintf("%.17g",d[[j]])
    write.table(d,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
mat <- function(x,id,path) {
    d<-data.frame(id=id,x,check.names=FALSE)
    tab(d,path)
}
block <- function(name,seed) {
    code<-readLines(file.path(src,"vignettes",name))
    at<-grep(seed,code,fixed=TRUE)[1L]
    stopifnot(!is.na(at))
    end<-at+which(code[(at+1L):length(code)]=="```")[1L]-1L
    e<-new.env(parent=globalenv())
    eval(parse(text=code[at:end]),e)
    e
}
profile <- function(key,data,weights,submitted=NULL,subject_fit=FALSE) {
    base<-file.path(out,key);stopifnot(dir.create(base))
    n<-nrow(data$geno);m<-ncol(data$geno)
    ids<-rownames(data$geno)
    if(is.null(ids)||anyDuplicated(ids)||any(ids==""))ids<-sprintf("s%05d",seq_len(n))
    vars<-colnames(data$geno)
    if(is.null(vars)||anyDuplicated(vars)||any(vars==""))vars<-sprintf("v%04d",seq_len(m))
    covar<-as.matrix(data$covar);if(is.null(colnames(covar)))colnames(covar)<-paste0("c",seq_len(ncol(covar)))
    geno<-as.matrix(data$geno);colnames(geno)<-vars
    if(is.null(submitted))submitted<-CalcSumstats(anno=data$anno,geno=geno,pheno=data$pheno,covar=covar)
    sums<-submitted$sumstats
    stopifnot(nrow(sums)==m,ncol(submitted$ld)==m)
    ld<-submitted$ld;colnames(ld)<-vars
    tab(data.frame(id=vars,sums,check.names=FALSE),file.path(base,"input.tsv"))
    mat(ld,vars,file.path(base,"ld.tsv"))
    mat(geno,ids,file.path(base,"genotypes.tsv"))
    mat(covar,ids,file.path(base,"covariates.tsv"))
    tab(data.frame(id=ids,pheno=as.numeric(data$pheno)),file.path(base,"phenotypes.tsv"))
    tab(data.frame(id=vars,anno=as.integer(data$anno)),file.path(base,"annotations.tsv"))
    saveRDS(submitted,file.path(base,"sumstats.rds"))
    withoutMAF<-data.frame(id=vars,anno=sums$anno,beta=sums$beta,se=sums$se)
    tab(withoutMAF,file.path(base,"input-without-maf.tsv"))
    write_fit <- function(fit,dir) {
        saveRDS(fit,file.path(dir,"fit.rds"))
        for(field in c("Pvals","Betas","Counts")) {
            val<-slot(fit,field)
            if(!is.null(val))tab(as.data.frame(val),file.path(dir,paste0(tolower(field),".tsv")))
        }
    }
    options <- list(full=list(maf=sums$maf,ld=ld,weights=weights),
                    independent=list(weights=weights),ld_only=list(ld=ld,weights=weights),
                    maf_only=list(maf=sums$maf,weights=weights))
    if(key=="vignette-three")options$alternative<-list(maf=sums$maf,ld=ld,weights=c(1,4,9))
    if(key=="mouse")options$tuned<-list(maf=sums$maf,ld=ld,weights=c(1,3,7),eps=.75,lambda=c(.9,1.1,1.25),pval_weights=c(.3,.2,.5))
    for(name in names(options)) {
        dir<-file.path(base,name);dir.create(dir)
        cond<-character()
        set.seed(204L)
        fit<-withCallingHandlers(do.call(AllelicSeries::COASTSS,c(list(anno=sums$anno,beta=sums$beta,se=sums$se),options[[name]])),
            warning=function(w){cond<<-c(cond,conditionMessage(w));invokeRestart("muffleWarning")})
        write_fit(fit,dir);writeLines(unique(cond),file.path(dir,"conditions.txt"))
    }
    if(subject_fit) {
        dir<-file.path(base,"genotype");dir.create(dir);cond<-character();set.seed(204L)
        fit<-withCallingHandlers(COAST(anno=data$anno,geno=geno,pheno=data$pheno,covar=covar,weights=weights),
                warning=function(w){cond<<-c(cond,conditionMessage(w));invokeRestart("muffleWarning")})
        write_fit(fit,dir);writeLines(unique(cond),file.path(dir,"conditions.txt"))
    }
    writeLines(jsonlite::toJSON(list(cohort=n,variants=m,annotations=as.list(table(data$anno)),weights=weights,
               synthetic=key!="mouse",summary_profiles=names(options),genotype_fit=subject_fit,
               release=as.character(packageVersion("AllelicSeries"))),auto_unbox=TRUE,pretty=TRUE),file.path(base,"case.json"))
}
# This public backcross consists of 250 male mice. Convert the original two
# marker genotype states (1, 2) to 0/1 non-reference allele dosage. Group by
# physical chromosome solely to exercise arbitrary annotation classes.
load(file.path(refs,"hyper.RData"))
chroms<-c("1","4","15")
observed<-lapply(chroms,function(chr) {
    x<-hyper$geno[[chr]]$data
    j<-order(-colSums(!is.na(x)),seq_len(ncol(x)))[1:2]
    x[,j,drop=FALSE]-1L
})
geno<-do.call(cbind,observed)
stopifnot(all(complete.cases(geno)),nrow(geno)==250L,all(geno %in% c(0L,1L)),length(unique(hyper$pheno$sex))==1L)
d<-list(anno=rep(1:3,each=2),geno=geno,pheno=hyper$pheno$bp,covar=matrix(1,nrow(geno),1L,dimnames=list(NULL,"intercept")))
profile("mouse",d,weights=c(1,2,3),subject_fit=TRUE)
for (spec in list(c("vignette-three","101","3"),c("vignette-four","102","4"))) {
    e<-block("coast_ss.Rmd",paste0("withr::local_seed(",spec[2],")"))
    profile(spec[1],e$data,weights=seq_len(as.integer(spec[3])),submitted=e$sumstats)
}
e<-block("coast.Rmd","set.seed(101)")
profile("vignette-genotype",e$data,weights=c(1,2,3),subject_fit=TRUE)
writeLines("PASS",file.path(out,"COMPLETE"))
