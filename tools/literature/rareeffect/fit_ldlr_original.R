# Compare the archived estimator on measured GEUVADIS expression and 1000G recorded sex.
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]
for (panel in c("expression","binary")) {
  input <- file.path(root,"inputs",panel)
  d <- read.delim(file.path(input,"samples.tsv"),check.names=FALSE)
  quantitative <- panel=="expression"
  if (quantitative) {
    null <- lm(phenotype ~ male + FIN + GBR + TSI + YRI, data=d)
    modglmm <- list(sampleID=d$sample_id,residuals=unname(residuals(null)))
    exported <- data.frame(sample_id=d$sample_id,residual=modglmm$residuals)
  } else {
    null <- glm(phenotype ~ factor(population),data=d,family=binomial())
    modglmm <- list(sampleID=d$sample_id,y=d$phenotype,fitted.values=unname(fitted(null)),
                    linear.predictors=unname(null$linear.predictors),coefficients=unname(coef(null)),
                    obj.noK=null)
    exported <- data.frame(sample_id=d$sample_id,phenotype=modglmm$y,mu=modglmm$fitted.values,
                           offset=modglmm$linear.predictors-modglmm$coefficients[1])
  }
  options(digits=17)
  write.table(exported,file.path(input,"null.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  save(modglmm,file=file.path(input,"null.rda"))
  for (mac in c(3L,10L)) for (ar in c(FALSE,TRUE)) {
    folder <- file.path(root,"direct",paste(panel,mac,if(ar)"ridge" else "default",sep="-"))
    dir.create(folder,showWarnings=FALSE,recursive=TRUE)
    set.seed(74065)
    SAIGE::run_RareEffect(rdaFile=file.path(input,"null.rda"),chrom="19",geneName="LDLR",
      groupFile=file.path(input,"LDLR.group"),traitType=if (quantitative) "quantitative" else "binary",
      bedFile=file.path(input,"locus.bed"),bimFile=file.path(input,"locus.bim"),famFile=file.path(input,"locus.fam"),
      macThreshold=mac,collapseLoF=FALSE,collapsemis=FALSE,collapsesyn=FALSE,apply_AR=ar,outputPrefix=file.path(folder,"result"))
  }
}
