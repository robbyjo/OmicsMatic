# Independent direct 0.9.1 oracle on public study-style models; no application bridge.
args <- commandArgs(TRUE); stopifnot(length(args)==2)
.libPaths(c(args[1],.libPaths()))
root <- args[2]; dir.create(root,recursive=TRUE,showWarnings=FALSE)
stopifnot(requireNamespace("kernelshap"),packageVersion("kernelshap")=="0.9.1")
options(digits=17)
put <- function(x,filename) write.table(x,filename,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
writeX <- function(x,path) put(data.frame(sample=rownames(x),x,check.names=FALSE),path)
fromdisk <- function(x,path){writeX(x,path);r<-read.delim(path,check.names=FALSE);rownames(r)<-r[[1]];r[-1]}
d <- datasets::infert
x <- model.matrix(~age+parity+induced+spontaneous+education+age:parity+I(age^2)+I(spontaneous^2)+induced:parity,d)[,-1,drop=FALSE]
train <- seq_len(nrow(x))%%4!=0
fold <- (seq_len(sum(train))%%5L)+1L
model <- glmnet::cv.glmnet(x[train,],d$case[train],family="binomial",alpha=.5,foldid=fold)
stopifnot(model$lambda.min != model$lambda.1se)
saveRDS(model,file.path(root,"cvglmnet.rds"))
dat <- as.data.frame(x[which(!train)[1:3],,drop=FALSE])
bg <- as.data.frame(x[which(train)[1:24],,drop=FALSE])
rownames(dat)<-paste0("test",seq_len(nrow(dat)));rownames(bg)<-paste0("bg",seq_len(nrow(bg)))
dat <- fromdisk(dat,file.path(root,"data.tsv"));bg <- fromdisk(bg,file.path(root,"background.tsv"))
w <- c(0,rep(1:5,length.out=23))
weights <- data.frame(sample=rownames(bg),weight=w);put(weights[nrow(weights):1,],file.path(root,"weights.tsv"))
beta <- as.matrix(coef(model,s="lambda.min"))
put(data.frame(feature=rownames(beta),lambda.min=beta[,1]),file.path(root,"coef.tsv"))
# A second fitted generalized linear model exercises standard stats::predict with newdata.
simple <- stats::glm(case~age+parity+induced+spontaneous,data=d[train,],family=binomial)
saveRDS(simple,file.path(root,"glm.rds"))
put(data.frame(key=c("R","kernelshap","glmnet","source","participants","features","train","eval","background","lambda.min","lambda.1se"),
   value=c(R.version.string,as.character(packageVersion("kernelshap")),as.character(packageVersion("glmnet")),
       "datasets::infert",nrow(d),ncol(x),sum(train),nrow(dat),nrow(bg),model$lambda.min,model$lambda.1se)),file.path(root,"panel.tsv"))
cvpred <- function(object,newdata,scale,penalty) predict(object,newx=as.matrix(newdata),s=penalty,type=scale)
risk <- function(object,newdata) cvpred(object,newdata,"response","lambda.min")
score <- function(object,newdata) cvpred(object,newdata,"link","lambda.min")
one_se <- function(object,newdata) cvpred(object,newdata,"link","lambda.1se")
glm_pred <- function(object,newdata) as.numeric(predict(object,newdata=newdata,type="response"))
multi <- function(object,newdata) cbind(t1=plogis(0.3+0.14*newdata[,1]), t2=plogis(-0.7-0.08*newdata[,1]))
reference <- function(name,object,predictor,mode,features=names(dat),weight=w,m=NULL,iter=100L,tol=.005,seed=15L,degree=1L) {
  xx<-dat[,features,drop=FALSE]; bb<-bg[,features,drop=FALSE]
  if(length(features)!=ncol(dat)) {writeX(xx,file.path(root,paste0(name,".data.tsv")));writeX(bb,file.path(root,paste0(name,".bg.tsv")))}
  a<-list(object=object,X=xx,bg_X=bb,pred_fun=predictor,bg_w=weight,seed=seed,verbose=FALSE,max_iter=iter,tol=tol)
  if(mode!="auto") {a$exact<-mode=="exact";a$hybrid_degree<-if(mode=="sampling")0L else degree}
  if(!is.null(m))a$m<-m
  z<-do.call(kernelshap::kernelshap,a)
  last<-as.matrix(z$predictions);outputs<-colnames(last); if(is.null(outputs))outputs<-"prediction"
  mat<-if(is.matrix(z$S))list(z$S)else z$S
  ses<-if(is.null(z$SE)) NULL else if(is.matrix(z$SE))list(z$SE)else z$SE
  dir<-file.path(root,name);dir.create(dir)
  sv<-list();pr<-list()
  for(k in seq_along(mat)){
   sv[[k]]<-data.frame(sample=rep(rownames(xx),each=ncol(xx)),output=outputs[k],feature=rep(features,nrow(xx)),
    shap=as.vector(t(mat[[k]])),se=if(is.null(ses)) NA_real_ else as.vector(t(ses[[k]])))
   pr[[k]]<-data.frame(sample=rownames(xx),output=outputs[k],prediction=last[,k],baseline=z$baseline[k])
  }
  put(do.call(rbind,sv),file.path(dir,"shap.tsv"));put(do.call(rbind,pr),file.path(dir,"predictions.tsv"))
  put(data.frame(sample=rownames(xx),iterations=if(is.null(z$n_iter))0 else z$n_iter,
    converged=if(is.null(z$converged))"true" else tolower(z$converged)),file.path(dir,"diagnostics.tsv"))
}
reference("exact-link",model,score,"exact")
reference("exact-risk",model,risk,"exact")
reference("one-se",model,one_se,"exact")
reference("hybrid-risk",model,risk,"hybrid",m=32L,iter=20L,tol=.02)
reference("nonconverged",model,risk,"hybrid",m=28L,iter=2L,tol=1e-15)
reference("sampling",model,risk,"sampling",m=160L,iter=6L,tol=.02)
reference("auto-link",model,score,"auto")
reference("standard-glm",simple,glm_pred,"exact",c("age","parity","induced","spontaneous"))
reference("one-feature",0,multi,"exact","age")
put(data.frame(feature=c("(Intercept)","age"),t1=c(.3,.14),t2=c(-.7,-.08)),file.path(root,"one-feature.coef.tsv"))

# Six features and m=12 can draw a singular weighted design in the unmodified package.
features6 <- names(dat)[1:6]
sx <- dat[,features6,drop=FALSE]; sb <- bg[,features6,drop=FALSE]
writeX(sx,file.path(root,"singular.data.tsv"));writeX(sb,file.path(root,"singular.bg.tsv"))
put(data.frame(feature=c("(Intercept)",features6),risk=c(0,rep(.1,6))),file.path(root,"singular.coef.tsv"))
failure <- tryCatch({
  kernelshap::kernelshap(1,X=sx,bg_X=sb,pred_fun=function(object,newdata)plogis(.1*rowSums(newdata)),
    exact=FALSE,hybrid_degree=0L,m=12L,max_iter=2L,seed=42L,verbose=FALSE)
  NA_character_
},error=conditionMessage)
stopifnot(!is.na(failure),grepl("singular",failure,ignore.case=TRUE))
writeLines(failure,file.path(root,"singular-error.txt"))
