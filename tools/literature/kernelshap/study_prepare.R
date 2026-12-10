# Prepare public NHANES inputs privately and exercise the original P191 coefficient sets.
# Rscript --vanilla study_prepare.R REFERENCE_DIR NEW_DIR
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
refs <- normalizePath(args[1]); dest <- args[2]
stopifnot(!dir.exists(dest),dir.create(dest))
options(digits=17)
write_tab <- function(x,file) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
xpt <- function(stem) foreign::read.xport(file.path(refs,paste0(stem,"_J.xpt")))
d <- xpt("DEMO")[c("SEQN","RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR")]
m <- xpt("MCQ")[c("SEQN","MCQ010")]
b <- xpt("BMX")[c("SEQN","BMXBMI","BMXWAIST")]
s <- xpt("SMQ")[c("SEQN","SMQ020")]
stopifnot(all(vapply(list(d,m,b,s),function(x) !anyDuplicated(x$SEQN),logical(1))))
p <- Reduce(function(x,y) merge(x,y,by="SEQN",sort=TRUE),list(d,m,b,s))
p <- subset(p,RIDAGEYR>=20 & RIAGENDR %in% 1:2 & MCQ010 %in% 1:2 & SMQ020 %in% 1:2)
p <- na.omit(data.frame(sample=paste0("N",p$SEQN),age=p$RIDAGEYR,male=as.integer(p$RIAGENDR==1),
 bmi=p$BMXBMI,waist_cm=p$BMXWAIST,ever_smoked_100=as.integer(p$SMQ020==1),income_poverty_ratio=p$INDFMPIR,
 asthma=as.integer(p$MCQ010==1),survey_group=factor(p$RIDRETH3)))
features <- c("age","male","bmi","waist_cm","ever_smoked_100","income_poverty_ratio")
# The NHANES stratum is self-reported race/Hispanic origin.
draw <- function(df,by,frac,seed) {
 set.seed(seed)
 as.data.frame(dplyr::ungroup(dplyr::slice_sample(dplyr::group_by(df,dplyr::across(dplyr::all_of(by))),prop=frac)))
}
training <- draw(p,"male",0.8,42);test <- p[!p$sample %in% training$sample,]
stopifnot(!any(training$sample %in% test$sample),nrow(training)+nrow(test)==nrow(p))
fg <- draw(test,c("survey_group","asthma"),min(1,500/nrow(test)),123)
bg <- draw(training,c("survey_group","asthma"),min(1,250/nrow(training)),42)
x <- as.matrix(training[,features]);y <- as.factor(training$asthma)
best_auc <- -Inf
for(a in seq(0,1,length.out=11)) {
 set.seed(42)
 fit <- glmnet::cv.glmnet(x=x,y=y,family="binomial",alpha=a,nlambda=40,nfolds=5,type.measure="auc",standardize=TRUE,keep=TRUE,parallel=FALSE)
 auc <- max(fit$cvm,na.rm=TRUE)
 if(auc>best_auc) {best_auc<-auc;model<-fit;best_alpha<-a}
}
panel <- file.path(dest,"nhanes");dir.create(panel)
write_tab(training[,c("sample",features,"asthma")],file.path(panel,"training.tsv"))
coef <- as.matrix(stats::coef(model,s="lambda.min"))
write_tab(data.frame(feature=rownames(coef),asthma=coef[,1]),file.path(panel,"model.tsv"))
write_tab(fg[,c("sample",features)],file.path(panel,"data.tsv"))
write_tab(bg[,c("sample",features)],file.path(panel,"background.tsv"))
write_tab(data.frame(sample=fg$sample,stratum=paste0("survey_",fg$survey_group)),file.path(panel,"strata.tsv"))
write_tab(data.frame(feature=features,group=c("Age","Sex","Anthropometry","Anthropometry","Survey","Survey")),file.path(panel,"groups.tsv"))
saveRDS(model,file.path(panel,"local-model.rds"))
mdiff <- vapply(c("link","response"),function(type) {
 obs<-as.numeric(predict(model,newx=as.matrix(fg[,features]),s="lambda.min",type=type))
 ref<-drop(coef[1,1]+as.matrix(fg[,features])%*%coef[-1,1]);if(type=="response") ref<-plogis(ref)
 max(abs(obs-ref))
},numeric(1))
stopifnot(all(mdiff<1e-12))
st <- as.data.frame(readxl::read_excel(file.path(refs,"mmc2.xlsx"),sheet="Table S4",range="A1:D955"))
names(st) <- c("disease","model","variable","beta")
stopifnot(nrow(st)==954,!anyNA(st),!anyDuplicated(st[1:3]))
st <- st[st$model=="model_5_all",];stopifnot(nrow(st)==232)
outcomes <- unique(st$disease)
cols <- c("age","male",paste0("PC",1:15),"PGS",paste0("mca_axis_",1:20))
co <- matrix(0,length(cols)+1,length(outcomes),dimnames=list(c("(Intercept)",cols),outcomes))
for(i in seq_len(nrow(st))) {
 var<-sub(paste0("^",st$disease[i],"_pgs$"),"PGS",st$variable[i])
 stopifnot(var %in% rownames(co));co[var,st$disease[i]]<-st$beta[i]
}
stopifnot(all(co["male",c("breast_cancer","prostate_cancer")]==0))
pub <- file.path(dest,"published");dir.create(pub)
write_tab(data.frame(feature=rownames(co),co,check.names=FALSE),file.path(pub,"model.tsv"))
# Only the coefficients are from P191. Designed covariates exercise all of them.
make_grid <- function(n,offset) {
 i<-seq_len(n)+offset;j<-seq_along(cols)
 mat<-outer(i,j,function(x,y) sin(x*y/7)+cos((3*x+y)/11));colnames(mat)<-cols
 mat[,"age"]<-20+(i*17)%%60;mat[,"male"]<-i%%2
 data.frame(sample=paste0("constructed_",i),mat,check.names=FALSE)
}
pf<-make_grid(3,31);pb<-make_grid(9,0)
write_tab(pf,file.path(pub,"data.tsv"));write_tab(pb,file.path(pub,"background.tsv"))
write_tab(data.frame(sample=pf$sample,stratum=c("one","one","two")),file.path(pub,"strata.tsv"))
write_tab(data.frame(feature=cols,group=c("Age","Sex",rep("PC",15),"PGS",rep("MCA",20))),file.path(pub,"groups.tsv"))
meta<-list(status="PASS",nhanes=list(eligible=nrow(p),train=nrow(training),test=nrow(test),foreground=nrow(fg),background=nrow(bg),
 features=features,survey_group_count=nlevels(droplevels(fg$survey_group)),glmnet=as.character(packageVersion("glmnet")),
 selected_alpha=best_alpha,model_coefficient_prediction_difference=as.list(mdiff),
 eligibility="Age 20+, complete measures; no survey weights in this software comparison."),
 published=list(table="Table S4 A1:D955",table_rows=954L,full_model_rows=232L,coefficients_by_outcome=as.list(table(st$disease)),
 nonzero_by_outcome=as.list(tapply(st$beta!=0,st$disease,sum)),groups=5L,foreground=3L,background=9L,
 design="constructed; no study participant inputs"))
jsonlite::write_json(meta,file.path(dest,"STUDY-PANELS.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
