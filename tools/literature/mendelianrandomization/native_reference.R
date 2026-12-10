# Build native-comparison tables from one unmodified R package installation.
args <- commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()))
suppressPackageStartupMessages(library(MendelianRandomization))
out <- args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(digits=17)
write_tsv <- function(x,path) write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
lipid <- data.frame(variant_id=paste0("L",seq_along(ldlc)),beta_exposure=ldlc,se_exposure=ldlcse,beta_outcome=chdlodds,se_outcome=chdloddsse)
cal <- data.frame(variant_id=paste0("C",seq_along(calcium)),beta_exposure=calcium,se_exposure=calciumse,beta_outcome=fastgluc,se_outcome=fastglucse)
measured <- list(lipid=lipid,calcium=cal,three=lipid[1:3,],four=lipid[1:4,],single=lipid[1,])
extra <- list(weak_zero=lipid[1:4,],zero_outcome=lipid[1:4,],signed_flip=cal,permuted=cal[c(5,3,1,4,2,6),])
extra$weak_zero$beta_exposure[2]<-0;extra$zero_outcome$beta_outcome<-0
extra$signed_flip$beta_exposure[2]<- -extra$signed_flip$beta_exposure[2]
extra$signed_flip$beta_outcome[2]<- -extra$signed_flip$beta_outcome[2]
lens <- c(measured,extra)
r <- calc.rho;stopifnot(is.matrix(r)&&nrow(r)==6)
rownames(r)<-colnames(r)<-cal$variant_id
flip <- rep(1,6);flip[2]<- -1
mats <- list(calcium=r,signed_flip=r*(flip%o%flip),permuted=r)
for(name in names(lens)){
 d<-lens[[name]];write_tsv(d,file.path(out,paste0(name,"-input.tsv")))
 if(!is.null(mats[[name]])) {
  mat<-mats[[name]];write_tsv(data.frame(variant_id=rownames(mat),mat,check.names=FALSE),file.path(out,paste0(name,"-ld.tsv")))
  mat<-mat[d$variant_id,d$variant_id,drop=FALSE]
  object<-mr_input(bx=d$beta_exposure,bxse=d$se_exposure,by=d$beta_outcome,byse=d$se_outcome,snps=d$variant_id,correlation=mat)
 }else object<-mr_input(bx=d$beta_exposure,bxse=d$se_exposure,by=d$beta_outcome,byse=d$se_outcome,snps=d$variant_id)
 for(model in c("default","random","fixed"))for(distribution in c("normal","t-dist")){
  z<-suppressWarnings(mr_ivw(object,model=model,distribution=distribution))
  write_tsv(data.frame(model=z@Model,distribution=distribution,snps=z@SNPs,estimate=z@Estimate,std_error=z@StdError,
      ci_lower=z@CILower,ci_upper=z@CIUpper,p_value=z@Pvalue,rse=z@RSE,heterogeneity_q=z@Heter.Stat[1],
      heterogeneity_p=z@Heter.Stat[2],f_stat=if("Fstat"%in%slotNames(z))z@Fstat else NA_real_),
      file.path(out,paste(name,"ivw",model,distribution,"tsv",sep=".")))
 }
 if(nrow(d)>=3 && all(d$beta_exposure!=0)){
  z<-suppressWarnings(mr_egger(object))
  write_tsv(data.frame(term=c("slope","intercept"),snps=z@SNPs,estimate=c(z@Estimate,z@Intercept),std_error=c(z@StdError.Est,z@StdError.Int),
           ci_lower=c(z@CILower.Est,z@CILower.Int),ci_upper=c(z@CIUpper.Est,z@CIUpper.Int),p_value=c(z@Pvalue.Est,z@Pvalue.Int),
           rse=z@RSE,heterogeneity_q=z@Heter.Stat[1],heterogeneity_p=z@Heter.Stat[2],i_squared=z@I.sq),file.path(out,paste0(name,".egger.tsv")))
 }
}
write_tsv(data.frame(version=as.character(packageVersion("MendelianRandomization")),R=as.character(getRversion())),file.path(out,"version.tsv"))
