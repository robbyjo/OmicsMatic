# Refit the independent NHANES control with the dated model release, identical design and CV settings.
# R_LIBS_USER=HISTORICAL_LIBRARY R450/bin/Rscript --vanilla study_historical.R PANELS NEW_PANELS
args<-commandArgs(TRUE);stopifnot(length(args)==2,!dir.exists(args[2]),dir.create(args[2]))
stopifnot(as.character(getRversion())=="4.5.0",packageDescription("glmnet")$Version=="4.1-8",
 as.character(packageVersion("kernelshap"))=="0.9.1")
options(digits=17)
for(panel in c("nhanes","published")) {
 src<-file.path(args[1],panel);dst<-file.path(args[2],panel);dir.create(dst)
 files<-c("data.tsv","background.tsv","groups.tsv","strata.tsv","model.tsv")
 stopifnot(all(file.copy(file.path(src,files),dst)))
}
src<-file.path(args[1],"nhanes");dst<-file.path(args[2],"nhanes")
train<-read.delim(file.path(src,"training.tsv"),check.names=FALSE)
ref<-read.delim(file.path(src,"model.tsv"),check.names=FALSE)
x<-as.matrix(train[,ref$feature[-1]]);y<-as.factor(train$asthma)
best_auc<--Inf
for(a in seq(0,1,length.out=11)) {
 set.seed(42)
 fit<-glmnet::cv.glmnet(x=x,y=y,family="binomial",alpha=a,nlambda=40,nfolds=5,type.measure="auc",standardize=TRUE,keep=TRUE,parallel=FALSE)
 auc<-max(fit$cvm,na.rm=TRUE)
 if(auc>best_auc) {best_auc<-auc;model<-fit;best_alpha<-a}
}
cf<-as.matrix(stats::coef(model,s="lambda.min"))
stopifnot(identical(rownames(cf),ref$feature))
write.table(data.frame(feature=rownames(cf),asthma=cf[,1]),file.path(dst,"model.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
saveRDS(model,file.path(dst,"local-model.rds"))
cat(sprintf('{"R":"4.5.0","glmnet":"4.1-8","kernelshap":"0.9.1","selected_alpha":%.17g,"max_coefficient_difference_from_control_glmnet_5":%.17g}\n',
 best_alpha,max(abs(cf[,1]-ref$asthma))),file=file.path(args[2],"historical-model.json"))
