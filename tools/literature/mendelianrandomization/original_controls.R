# Extract the package's measured human GWAS examples and compute direct reference S4 fits.
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
suppressPackageStartupMessages(library(MendelianRandomization))
root <- a[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE)
options(digits=17)
write_tsv <- function(d,name) {
  # Preserve double round trips when creating the input interchange.
  for (k in names(d)) if (is.double(d[[k]])) d[[k]] <- sprintf("%.17g",d[[k]])
  write.table(d,file.path(root,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
lipids <- data.frame(variant_id=sprintf("lipid_%02d",seq_along(ldlc)),beta_exposure=ldlc,
                     se_exposure=ldlcse,beta_outcome=chdlodds,se_outcome=chdloddsse,
                     effect_allele=lipid_effect,other_allele=lipid_other)
ca <- data.frame(variant_id=sprintf("calcium_%02d",seq_along(calcium)),beta_exposure=calcium,
                 se_exposure=calciumse,beta_outcome=fastgluc,se_outcome=fastglucse)
stopifnot(nrow(lipids)==28L,nrow(ca)==6L)
ld <- calc.rho
dimnames(ld) <- list(ca$variant_id,ca$variant_id)
reversed <- ca
sgn <- c(1,-1,1,-1,1,1)
reversed$beta_exposure <- sgn*ca$beta_exposure
reversed$beta_outcome <- sgn*ca$beta_outcome
revld <- ld*(sgn%o%sgn)
write_tsv(lipids,"lipids.tsv")
write_tsv(lipids[1,,drop=FALSE],"one.tsv")
write_tsv(ca,"calcium.tsv")
write_tsv(reversed,"reversed.tsv")
write_ld <- function(m,name) {
  # Permute both axes independently. The adapter must align by label.
  m <- m[c(5,1,4,6,3,2),c(4,2,1,5,3,6),drop=FALSE]
  write_tsv(data.frame(variant_id=rownames(m),m,check.names=FALSE),name)
}
write_ld(ld,"calcium-ld.tsv")
write_ld(revld,"reversed-ld.tsv")
sing <- ld;sing[2,] <- sing[1,];sing[,2] <- sing[,1]
write_ld(sing,"singular-ld.tsv")
mv <- list()
for (e in c("LDL","HDL","triglycerides")) {
  d <- lipids; d$exposure <- e
  if(e=="HDL"){d$beta_exposure<-hdlc;d$se_exposure<-hdlcse}
  if(e=="triglycerides"){d$beta_exposure<-trig;d$se_exposure<-trigse}
  mv[[e]]<-d
}
write_tsv(do.call(rbind,mv),"multivariable.tsv")
uni <- function(d,ld=NULL) {
  args <- list(bx=d$beta_exposure,bxse=d$se_exposure,by=d$beta_outcome,byse=d$se_outcome,
               snps=d$variant_id,exposure="exposure",outcome="outcome")
  if (!is.null(d$effect_allele)){args$effect_allele<-d$effect_allele;args$other_allele<-d$other_allele}
  if(!is.null(ld)) args$correlation <- ld
  do.call(mr_input,args)
}
x <- cbind(LDL=ldlc,HDL=hdlc,triglycerides=trig)
s <- cbind(LDL=ldlcse,HDL=hdlcse,triglycerides=trigse)
rownames(x)<-rownames(s)<-lipids$variant_id
multi <- mr_mvinput(bx=x,bxse=s,by=chdlodds,byse=chdloddsse,snps=lipids$variant_id,
                    exposure=colnames(x),outcome="outcome",effect_allele=lipid_effect,other_allele=lipid_other)
L <- uni(lipids);C <- uni(ca,ld);F <- uni(reversed,revld);O <- uni(lipids[1,,drop=FALSE])
fits <- list(ivw_ldl=mr_ivw(L),ivw_fixed=mr_ivw(L,model="fixed"),ivw_random_t=mr_ivw(L,model="random",distribution="t-dist",alpha=.01),
             ivw_linked=mr_ivw(C,correl=TRUE),ivw_flipped=mr_ivw(F,correl=TRUE),ivw_single=mr_ivw(O),
             egger_ldl=mr_egger(L),egger_linked=mr_egger(C,correl=TRUE),egger_flipped=mr_egger(F,correl=TRUE),
             median_weighted=mr_median(L,weighting="weighted",iterations=500,seed=804L),
             median_penalized=mr_median(L,weighting="penalized",iterations=500,seed=804L),
             median_simple_t=mr_median(L,weighting="simple",distribution="t-dist",iterations=500,seed=804L),
             mvivw_fixed=mr_mvivw(multi,model="fixed"),mvivw_random=mr_mvivw(multi,model="random"),
             mvlasso_default=mr_mvlasso(multi),mvlasso_lambda=mr_mvlasso(multi,lambda=.5,orientate=2L))
for(name in names(fits)) saveRDS(fits[[name]],file.path(root,paste0(name,".rds")))
bad <- tryCatch({mr_ivw(uni(ca,sing),correl=TRUE);FALSE},error=function(e)TRUE)
stopifnot(bad)
stopifnot(isTRUE(all.equal(fits$ivw_linked@Estimate,fits$ivw_flipped@Estimate,tolerance=1e-13)),
          isTRUE(all.equal(fits$egger_linked@Estimate,fits$egger_flipped@Estimate,tolerance=1e-13)))
write_tsv(data.frame(R=as.character(getRversion()),package=as.character(packageVersion("MendelianRandomization")),
                     glmnet=as.character(packageVersion("glmnet")),lipid_n=nrow(lipids),calcium_n=nrow(ca),
                     negative_ld_pairs=sum(ld[lower.tri(ld)]<0),singular_fit_rejected=bad),"versions.tsv")
