# Direct calls to original R packages. No OmicsMatic classes or worker resources are used.
a <- commandArgs(TRUE)
if (length(a) != 4L) stop("Usage: Rscript direct.R family inputs output release")
family <- a[1]; inp <- a[2]; dest <- a[3]; edition <- a[4]
stopifnot(dir.create(dest, recursive=FALSE))
options(digits=17)
read_tsv <- function(n) read.delim(file.path(inp,n),check.names=FALSE,stringsAsFactors=FALSE)
write_tsv <- function(x,n) write.table(x,file.path(dest,n),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE,na="NA")
mat <- function(n) { d <- read_tsv(n); out <- as.matrix(d[,-1,drop=FALSE]); rownames(out)<-d[[1]];out }
matrix_out <- function(m,n) write_tsv(data.frame(id=rownames(m),m,check.names=FALSE),n)
axis_out <- function(ids,n) write_tsv(data.frame(position=seq_along(ids),id=ids),n)
check <- function(pkg) {
  v <- as.character(packageDescription(pkg)$Version)
  if (v != edition) stop(sprintf("Expected %s %s, found %s",pkg,edition,v))
  writeLines(c(v,as.character(getRversion())), file.path(dest,"edition.txt"))
}

if (family=="metafor") {
  check("metafor"); d <- read_tsv("bin1.tsv")
  for (method in c("FE","DL","REML")) {
    fit <- metafor::rma.uni(yi=d$yi,sei=d$se,method=method)
    write_tsv(data.frame(term=rownames(fit$b),estimate=as.numeric(fit$b),se=fit$se,
                         statistic=fit$zval,p=fit$pval,ci_lower=fit$ci.lb,ci_upper=fit$ci.ub),paste0(method,"-coefficients.tsv"))
    fields <- c("k","p","tau2","I2","H2","QE","QEp","QM","QMp")
    stats <- as.data.frame(setNames(lapply(fields,function(k)as.numeric(fit[[k]])),fields))
    write_tsv(stats,paste0(method,"-model.tsv"))
    write_tsv(data.frame(row=seq_len(nrow(d)),study=d$study,effect=d$yi,variance=d$se^2,
                         weight_percent=as.numeric(weights(fit))),paste0(method,"-weights.tsv"))
  }
} else if (family=="qvalue") {
  check("qvalue"); d <- read_tsv("pvalues.tsv")
  for (estimator in c("default","fixed085")) {
  fit <- if (estimator=="fixed085") qvalue::qvalue(d$p,lambda=.85,lfdr.out=TRUE,fdr.level=.05) else qvalue::qvalue(d$p,lfdr.out=TRUE,fdr.level=.05)
  write_tsv(data.frame(row=seq_len(nrow(d)),id=d$id,p=d$p,qvalue=fit$qvalues,lfdr=fit$lfdr,
                       significant=fit$significant),paste0(estimator,"-rows.tsv"))
  write_tsv(data.frame(pi0=fit$pi0,pi1=1-fit$pi0,n=length(d$p)),paste0(estimator,"-pi0.tsv"))
  }
} else if (family=="pheatmap") {
  check("pheatmap"); m <- mat("pheat.tsv"); f <- pheatmap::pheatmap(m,silent=TRUE)
  ri <- f$tree_row$order; ci <- f$tree_col$order; m <- m[ri,ci,drop=FALSE]
  gt <- f$gtable; fills <- gt$grobs[[which(gt$layout$name=="matrix")]]$children[[1L]]$gp$fill
  cm <- matrix(as.character(fills),nrow=nrow(m),ncol=ncol(m),dimnames=dimnames(m))
  axis_out(rownames(m),"row-order.tsv");axis_out(colnames(m),"column-order.tsv")
  matrix_out(m,"matrix.tsv");matrix_out(cm,"colors.tsv")
} else if (family=="complexheatmap") {
  check("ComplexHeatmap"); m <- mat("atac.tsv")
  row_ids <- readLines(file.path(inp,"stock-rows.txt"));col_ids <- readLines(file.path(inp,"stock-cols.txt"))
  pal <- read_tsv("colors.tsv"); ca <- read_tsv("condition.tsv");cp <- read_tsv("condition-colors.tsv")
  rownames(ca)<-ca$id
  grDevices::pdf(file.path(dest,"direct.pdf"),width=6,height=6)
  ann <- ComplexHeatmap::HeatmapAnnotation(condition=ca[colnames(m),"condition"],
    col=list(condition=setNames(cp$color,cp$value)))
  h <- ComplexHeatmap::Heatmap(m,name="ATAC",col=circlize::colorRamp2(pal$value,pal$color),
    top_annotation=ann,row_order=match(row_ids,rownames(m)),column_order=match(col_ids,colnames(m)),
    cluster_rows=FALSE,cluster_columns=FALSE)
  h <- ComplexHeatmap::draw(h)
  ri <- ComplexHeatmap::row_order(h);ci <- ComplexHeatmap::column_order(h)
  grDevices::dev.off()
  axis_out(rownames(m)[ri],"row-order.tsv");axis_out(colnames(m)[ci],"column-order.tsv")
  matrix_out(m[ri,ci,drop=FALSE],"matrix.tsv")
} else if (family=="mast") {
  check("MAST"); suppressPackageStartupMessages(library(MAST))
  d <- data.table::fread(cmd=paste("gzip -dc",shQuote(file.path(inp,"logcounts.tsv.gz"))),data.table=FALSE)
  m <- as.matrix(d[,-1]);rownames(m)<-d[[1]]; meta <- read_tsv("cells.tsv")
  stopifnot(identical(colnames(m), meta$cell))
  meta$group <- factor(meta$group,levels=c("rest","case"))
  cl <- data.frame(wellKey=meta$cell,group=meta$group,row.names=meta$cell)
  sca <- FromMatrix(exprsArray=m,cData=cl,fData=data.frame(primerid=rownames(m),row.names=rownames(m)))
  f <- zlm(~group,sca,method="bayesglm",ebayes=TRUE,parallel=FALSE)
  lr <- lrTest(f,"group",parallel=FALSE)
  h <- do.call(rbind,lapply(c(hurdle="hurdle",D="disc",C="cont"),function(k) {
    pp <- lr[,k,"Pr(>Chisq)"]
    data.frame(gene=rownames(m),component=c(hurdle="hurdle",disc="D",cont="C")[[k]],
      df=lr[,k,"df"],chisq=lr[,k,"lambda"],p_value=pp,p_adjust_bh=p.adjust(pp,method="BH"))
  }))
  write_tsv(h,"hurdle.tsv")
  co <- do.call(rbind,lapply(c("D","C"),function(k) {
    b<-coef(f,k);se<-se.coef(f,k)
    data.frame(gene=rep(rownames(b),ncol(b)),component=k,coefficient=rep(colnames(b),each=nrow(b)),estimate=as.numeric(b),std_error=as.numeric(se))
  }))
  write_tsv(co,"coefficients.tsv")
} else if (family=="lme4") {
  check("lme4"); suppressPackageStartupMessages(library(lme4))
  sleep <- lme4::sleepstudy
  sleep$late <- pmax(0,sleep$Days-5)
  write_tsv(sleep,"sleep.tsv")
  admissions <- as.data.frame(datasets::UCBAdmissions)
  admissions <- admissions[rep(seq_len(nrow(admissions)),admissions$Freq),]
  admissions <- data.frame(success=as.integer(admissions$Admit=="Admitted"),
                           female=as.integer(admissions$Gender=="Female"),Dept=admissions$Dept)
  write_tsv(admissions,"admissions.tsv")
  ep <- MASS::epil
  base <- ep[!duplicated(ep$subject),]
  follow <- data.frame(events=ep$y,post=1L,active_post=as.integer(ep$trt=="progabide"),weeks=2,patient=ep$subject)
  baseline <- data.frame(events=base$base,post=0L,active_post=0L,weeks=8,patient=base$subject)
  counts <- rbind(baseline,follow)
  write_tsv(counts,"epilepsy.tsv")
  fm <- events ~ post + active_post + offset(log(weeks)) + (1|patient)
  fits <- list(sleep=lmerTest::lmer(Reaction~Days+late+(1|Subject),sleep,REML=TRUE),
    admissions=lme4::glmer(success~female+(1|Dept),admissions,family=binomial,nAGQ=1),
    poisson=lme4::glmer(fm,counts,family=poisson(link="log"),nAGQ=1),
    negative_binomial=lme4::glmer.nb(fm,counts,nAGQ=1))
  for (name in names(fits)) {
    f <- fits[[name]]; b <- coef(summary(f)); vc <- as.data.frame(VarCorr(f)); ran <- ranef(f)[[1]]
    wr <- function(x,suffix) write_tsv(x,paste0(name,"-",suffix,".tsv"))
    wr(data.frame(term=rownames(b),estimate=b[,1],std_error=b[,2],statistic=b[,if(name=="sleep") "t value" else "z value"]),"fixed-effects")
    wr(data.frame(group=names(ranef(f))[1],level=rownames(ran),term="(Intercept)",estimate=ran[,"(Intercept)"]),"random-effects")
    wr(data.frame(group=vc$grp,term1=vc$var1,term2=vc$var2,variance_covariance=vc$vcov,sd_correlation=vc$sdcor),"variance-components")
    wr(data.frame(row=seq_along(fitted(f)),fitted=fitted(f),residual=residuals(f,type="response")),"fitted")
    if(name=="sleep") {
      wr(data.frame(term=rownames(b),df=b[,"df"],p_value=b[,"Pr(>|t|)"]),"inference")
      at <- as.data.frame(stats::anova(lme4::lmer(Reaction~Days+late+(1|Subject),sleep,REML=TRUE)))
      wr(data.frame(term=rownames(at),numerator_df=at[,"npar"],sum_squares=at[,"Sum Sq"],
                    mean_square=at[,"Mean Sq"],f_value=at[,"F value"]),"anova")
    }
    if(name %in% c("poisson","negative_binomial")) {
      wr(data.frame(term=rownames(b),z=b[,"z value"],p_value=b[,"Pr(>|z|)"]),"count-inference")
      if(name=="negative_binomial") writeLines(format(getME(f,"glmer.nb.theta"),digits=17),file.path(dest,"theta.txt"))
    }
  }
  writeLines(as.character(packageDescription("lmerTest")$Version),file.path(dest,"lmertest-edition.txt"))
} else stop("Unknown statistical comparison family")
