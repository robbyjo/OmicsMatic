# Run in a fresh directory prepared with the named public files in REFERENCE-GCS.json
# and the two source-pinned author scripts documented in the command guide.
library(readxl)
jar <- normalizePath(commandArgs(trailingOnly=TRUE)[1],mustWork=TRUE)
options(digits=17)
write.tsv <- function(x,name) write.table(x,name,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
matrix.file <- function(x,group,name) {
    stopifnot(ncol(x)==length(group),!is.null(rownames(x)),!is.null(colnames(x)))
    writeLines(c(paste(c("feature",colnames(x)),collapse="\t"),paste(c("group",group),collapse="\t")),name)
    write.table(x,name,append=TRUE,sep="\t",quote=FALSE,col.names=FALSE,na="NA")
}
run <- function(name,args,code=0) {
    rc <- system2("java",c("-jar",shQuote(jar),"metaboanalyst",args,"--out",name),
                  stdout=paste0(name,".stdout"),stderr=paste0(name,".stderr"))
    stopifnot(rc==code)
    if(code) stopifnot(file.exists(file.path(name,"WARNINGS.md")),!dir.exists(file.path(name,"results")))
}
read.out <- function(name,file) read.delim(file.path(name,"results",file),check.names=FALSE,stringsAsFactors=FALSE)
s5 <- "univ-70f15f7746.R"; s6 <- "univ-a38922a32b3205906c553aa13b368ab9475b50e2.R"
ref5 <- new.env();sys.source(s5,ref5)
ref6 <- new.env();sys.source(s6,ref6)
official <- function(x,src,pooled) src$.get.ttest.res(t(x),4:6,1:3,paired=FALSE,equal.var=pooled,nonpar=FALSE)
read.xlsx <- function(file,sheet,skip) as.data.frame(suppressMessages(read_excel(file,sheet=sheet,skip=skip,col_names=FALSE,col_types="text")))
pub <- function(name,d) {
    names(d)<-c("feature","fc","log2_fc","p")
    for(i in 2:4) d[[i]]<-as.numeric(d[[i]])
    write.tsv(d,paste0(name,".tsv"))
    run(name,c("--method","published","--input",paste0(name,".tsv")))
    got<-read.out(name,"published.tsv")
    stopifnot(identical(readBin(file.path(name,"results/volcano.png"),"raw",8),as.raw(c(137,80,78,71,13,10,26,10))))
    stopifnot(identical(d$feature,got$feature),isTRUE(all.equal(got$p,d$p,tolerance=1e-14)),
              all(as.logical(got$p_lt_0.05)==(d$p<0.05)),all(as.logical(got$neg_log10_p_gt_1.3)==(-log10(d$p)>1.3)))
    list(rows=nrow(d),p_lt_005=sum(d$p<0.05),neg_log10_gt_13=sum(-log10(d$p)>1.3),
         cutoff_difference=as.list(d$feature[(d$p<0.05)!=(-log10(d$p)>1.3)]))
}
a<-read.xlsx("p005.xlsx",1,1)
b<-read.xlsx("p133.xlsx",1,1)
q<-list(p005=pub("published5",a[c(1,3,4,5)]),p133=pub("published133",b[1:4]))
z<-read.xlsx("p133.xlsx",2,2)
x<-matrix(as.numeric(as.matrix(z[-1])),nrow=nrow(z),dimnames=list(z[[1]],paste0("s",1:6)))
# Use controls first so source orientation matches the authors' t.test call.
groups<-rep(c("sgGAL4","sgPTGES3"),each=3)
matrix.file(x,groups,"prepared.tsv")
basic<-c("--input","prepared.tsv","--case","sgPTGES3","--control","sgGAL4")
test <- function(name,extra,source,mat,pooled) {
    run(name,c(basic,"--variance",if(pooled)"pooled" else "welch",extra))
    actual<-read.out(name,"tests.tsv"); original<-official(mat,source,pooled)
    stopifnot(identical(actual$feature,rownames(mat)),identical(is.na(actual$p),is.na(unname(original[,2]))))
    delta<-c(p=max(abs(actual$p-original[,2]),na.rm=TRUE),stat=max(abs(actual$statistic-original[,1]),na.rm=TRUE))
    stopifnot(delta[1]<2e-12,delta[2]<2e-9)
    as.list(delta)
}
q$native_welch<-test("nativeWelch",c("--method","test"),ref5,x,FALSE)
q$native_pooled<-test("nativePooled",c("--method","test"),ref6,x,TRUE)
q$upstream5<-test("work5",c("--method","workflow","--preprocess","prepared","--source",s5),ref5,x,FALSE)
q$upstream6<-test("work6",c("--method","workflow","--preprocess","prepared","--source",s6),ref6,x,TRUE)
qnorm<-aroma.light::normalizeQuantile(x);dimnames(qnorm)<-dimnames(x)
q$quantile<-test("quantile",c("--method","workflow","--preprocess","quantile","--source",s5),ref5,qnorm,FALSE)
# Use the function from the authors' pinned script directly for their secondary analysis.
author <- new.env()
for(expr in parse("prepare.R")) if(is.call(expr) && identical(expr[[1]],as.name("<-")) &&
        identical(expr[[2]],as.name("get_ttest"))) eval(expr,author)
stopifnot(is.function(author$get_ttest))
fullAuthor<-try(author$get_ttest(qnorm,colnames(x)[1:3],colnames(x)[4:6]),silent=TRUE)
stopifnot(inherits(fullAuthor,"try-error"),grepl("essentially constant",as.character(fullAuthor)))
actual<-read.out("quantile","tests.tsv")
eligible<-is.finite(actual$p)
direct<-author$get_ttest(qnorm[eligible,,drop=FALSE],colnames(x)[1:3],colnames(x)[4:6])
effects<-read.out("quantile","median_effects.tsv")
matchFx<-match(direct$Gene,effects$feature)
stopifnot(max(abs(effects$signed_median_fold_case_over_control[matchFx]-direct$FoldChange))<1e-10)
idx<-match(direct$Gene,actual$feature);stopifnot(!anyNA(idx),max(abs(direct$pvalue-actual$p[idx]))<2e-12)
p0<-as.numeric(b[[4]]); idx<-match(b[[1]],rownames(x));stopifnot(!anyNA(idx))
near<-function(p) sum(abs(p[idx]-p0)<=5.1e-5*p0,na.rm=TRUE)
q$figure3<-list(normalized_rows=nrow(x),published=nrow(b),missing_from_figure=as.list(setdiff(rownames(x),b[[1]])),
                matched_welch=near(read.out("nativeWelch","tests.tsv")$p),
                matched_pooled=near(read.out("nativePooled","tests.tsv")$p),
                matched_author_quantile=near(actual$p),author_full_error=as.character(fullAuthor),author_excluded=as.list(actual$feature[!eligible]),author_diagnostic_rows=nrow(direct),
                rnf168=list(published=p0[1],native_welch=read.out("nativeWelch","tests.tsv")$p[idx[1]]))
raw<-read.delim("combined_protein.tsv",check.names=FALSE,stringsAsFactors=FALSE)
m<-as.matrix(raw[,paste(7:12,"Intensity")]);rownames(m)<-raw$Protein
matrix.file(m,rep(c("files7to9","files10to12"),each=3),"raw.tsv")
rawArgs<-c("--method","workflow","--input","raw.tsv","--case","files10to12","--control","files7to9","--variance","welch","--source",s5,"--preprocess","knn-log2-quantile","--neighbors","features","--zero","missing")
run("raw",rawArgs)
m[m==0]<-NA;keep<-rowMeans(is.na(m))<=0.5;m<-m[keep,,drop=FALSE]
filled<-impute::impute.knn(m)$data
m2<-aroma.light::normalizeQuantile(log2(filled));dimnames(m2)<-dimnames(m)
actual<-read.out("raw","tests.tsv");observed<-read.out("raw","tested_matrix.tsv")
stopifnot(identical(actual$feature,rownames(m2)),identical(observed$feature,rownames(m2)),
          max(abs(as.matrix(observed[,-1])-m2))<1e-11)
p<-unname(official(m2,ref5,FALSE)[,2])
stopifnot(identical(is.na(actual$p),is.na(p)),max(abs(actual$p-p),na.rm=TRUE)<2e-12)
expectedRatio<-rowMeans(filled[,4:6])/rowMeans(filled[,1:3])
prelog<-read.out("raw","prelog_effects.tsv")
stopifnot(max(abs(prelog$prelog_mean_ratio-signif(expectedRatio,5)))<1e-12)
q$raw<-list(untestable=sum(is.na(p)),input=nrow(raw),retained=nrow(m2),excluded=sum(!keep),imputed=sum(is.na(m)),
            matrix_cells=length(m2),max_matrix_error=max(abs(as.matrix(observed[,-1])-m2)),
            max_p_error=max(abs(actual$p-p),na.rm=TRUE),group_identity="PRIDE file numbers only")
# Constant positive groups exercise the change in the later release's fallback.
constant<-rbind(control=c(1,1,1,2,2,2),regular=c(1,2,5,2,6,8))
colnames(constant)<-colnames(x);matrix.file(constant,groups,"constant.tsv")
for(rev in c(s5,s6)) {
    name<-if(rev==s5)"constant5" else "constant6"
    run(name,c("--method","workflow","--input","constant.tsv","--case","sgPTGES3","--control","sgGAL4","--variance","welch","--preprocess","prepared","--source",rev))
    got<-read.out(name,"tests.tsv")
    stopifnot(got$original_t_failed[1],file.exists(file.path(name,"WARNINGS.md")))
    if(rev==s5) stopifnot(is.na(got$p[1])) else stopifnot(is.finite(got$p[1]))
    q[[name]]<-list(t_failed=TRUE,p=got$p[1])
}
run("missing",c("--method","workflow",basic,"--variance","welch","--source","absent.R","--preprocess","prepared"),3)
run("wrong",c("--method","workflow",basic,"--variance","welch","--source","prepare.R","--preprocess","prepared"),2)
q$controls<-list(missing_source_exit=3,wrong_source_exit=2)
q$packages<-as.list(sapply(c("aroma.light","impute","readxl"),function(s) as.character(packageVersion(s))))
q$R<-R.version.string
jsonlite::write_json(q,"qualification.json",auto_unbox=TRUE,pretty=TRUE,digits=16,na="null")
