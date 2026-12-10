# Direct kernelshap 0.9.1 with actual fitted glmnet and R summarization.
# Rscript --vanilla study_direct.R INPUT_PANEL identity|logit NEW_OUTPUT
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
panel<-args[1];link<-match.arg(args[2],c("identity","logit"));out<-args[3]
stopifnot(!dir.exists(out),dir.create(out))
options(digits=17)
tab<-function(f) read.delim(file.path(panel,f),check.names=FALSE,stringsAsFactors=FALSE)
write_tab<-function(df,f) write.table(df,file.path(out,f),row.names=FALSE,quote=FALSE,sep="\t",na="NA")
df<-tab("data.tsv");bg<-tab("background.tsv");model<-tab("model.tsv")
strata<-tab("strata.tsv");groups<-tab("groups.tsv");cols<-names(df)[-1]
stopifnot(identical(names(df),names(bg)),identical(model$feature,c("(Intercept)",cols)),identical(groups$feature,cols),
 identical(strata$sample,df$sample),!anyDuplicated(df$sample),!any(df$sample %in% bg$sample))
X<-as.matrix(df[,cols]);B<-as.matrix(bg[,cols]);beta<-as.matrix(model[,-1,drop=FALSE]);outputs<-colnames(beta)
linpredict<-function(object,newdata) {
 out<-sweep(as.matrix(newdata)%*%object[-1,,drop=FALSE],2,object[1,],"+")
 if(link=="logit") out<-plogis(out)
 out
}
if(file.exists(file.path(panel,"local-model.rds"))) {
 obj<-readRDS(file.path(panel,"local-model.rds"));requireNamespace("glmnet",quietly=TRUE)
 pfun<-function(object,newdata) as.numeric(predict(object,newx=as.matrix(newdata),s="lambda.min",type=if(link=="identity") "link" else "response"))
} else {obj<-beta;pfun<-linpredict}
set.seed(42)
k<-kernelshap::kernelshap(object=obj,X=X,bg_X=B,pred_fun=pfun,seed=42,verbose=FALSE)
mats<-if(is.list(k$S)) k$S else list(k$S)
smats<-if(is.null(k$SE)) lapply(mats,function(z) z*NA_real_) else if(is.list(k$SE)) k$SE else list(k$SE)
stopifnot(length(mats)==length(outputs))
pred<-linpredict(beta,X);base<-colMeans(linpredict(beta,B))
sh<-list();preds<-list();importance<-list()
for(j in seq_along(outputs)) {
 mat<-mats[[j]];stopifnot(identical(dim(mat),dim(X)),identical(colnames(mat),cols))
 sh[[j]]<-data.frame(sample=rep(df$sample,each=length(cols)),output=outputs[j],feature=rep(cols,nrow(df)),
   shap=as.vector(t(mat)),se=as.vector(t(smats[[j]])))
 preds[[j]]<-data.frame(sample=df$sample,output=outputs[j],prediction=pred[,j],baseline=k$baseline[j])
 stopifnot(max(abs(rowSums(mat)+base[j]-pred[,j]))<1e-8,abs(k$baseline[j]-base[j])<1e-10)
 strata_ix<-c(list(ALL=seq_len(nrow(df))),split(seq_len(nrow(df)),strata$stratum))
 for(s in names(strata_ix)) {
  z<-mat[strata_ix[[s]],,drop=FALSE]
  for(g in unique(groups$group)) {
   cols_g<-groups$feature[groups$group==g]
   importance[[length(importance)+1L]]<-data.frame(output=outputs[j],stratum=s,kind="group",term=g,n=nrow(z),
    signed_mean=mean(rowSums(z[,cols_g,drop=FALSE])),mean_abs=mean(abs(rowSums(z[,cols_g,drop=FALSE]))))
  }
  for(f in cols) importance[[length(importance)+1L]]<-data.frame(output=outputs[j],stratum=s,kind="feature",term=f,n=nrow(z),
   signed_mean=mean(z[,f]),mean_abs=mean(abs(z[,f])))
 }
}
write_tab(do.call(rbind,sh),"shap.tsv");write_tab(do.call(rbind,preds),"predictions.tsv");write_tab(do.call(rbind,importance),"importance.tsv")
# Use base R here so the archived interpreter only requires kernelshap and glmnet.
meta<-sprintf('{"kernelshap":"%s","R":"%s","case":"%s","link":"%s","features":%d,"foreground":%d,"background":%d,"outputs":%d,"exact":%s,"all_converged":%s}',
 as.character(packageVersion("kernelshap")),as.character(getRversion()),basename(panel),link,ncol(X),nrow(X),nrow(B),length(outputs),
 tolower(as.character(isTRUE(k$exact))),tolower(as.character(is.null(k$converged)||all(k$converged))))
writeLines(meta,file.path(out,"direct.json"))
