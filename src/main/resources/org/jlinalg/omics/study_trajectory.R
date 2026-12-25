# SPDX-License-Identifier: GPL-3.0-or-later
# Local R adapter for P128. The formulas are fixed and do not contain submitted text.
args <- commandArgs(TRUE)
skip <- function(s) { message(s); quit(status=3) }
if (args[1]!="-") {
    if (!dir.exists(args[1])) skip("Restore the R library specified by --library")
    .libPaths(c(args[1],.libPaths()))
}
options(warn=1,digits=17)
for (pkg in c("lme4","mgcv","gamm4","insight","datawizard","ggeffects")) {
    if (!requireNamespace(pkg,quietly=TRUE)) skip(paste("Install",pkg,"and its dependencies in the selected R library"))
}
version_of <- function(pkg) packageDescription(pkg)$Version
if (version_of("gamm4")!="0.2-6" || version_of("ggeffects")!="2.0.0")
    skip("Supply gamm4 0.2-6 and ggeffects 2.0.0 using --library. See ordered-trajectories.md")
suppressPackageStartupMessages({
    library(gamm4)
    library(ggeffects)
})
paper <- args[2]=="paper"
center <- as.numeric(args[3])
d <- read.delim("model-input.tsv",colClasses="character",na.strings=NULL,check.names=FALSE,
                fileEncoding="UTF-8",quote='"',comment.char="")
fac <- c("sex","IDs","prs_qtile",if (paper) "ancestry")
for (name in fac) d[[name]] <- factor(d[[name]],levels=sort(unique(d[[name]]),method="radix"))
for (name in setdiff(names(d),fac)) {
    d[[name]] <- type.convert(d[[name]],as.is=TRUE,tryLogical=FALSE)
    stopifnot(is.numeric(d[[name]]),all(is.finite(d[[name]])))
}
stopifnot(nlevels(d$prs_qtile)==4L,nlevels(d$sex)>=2L,!paper || nlevels(d$ancestry)>=2L)
form <- if (paper) {
    score ~ sex + education + apoe2dos + apoe4dos + pc_1 + pc_2 + pc_3 + pc_4 + pc_5 +
        pc_6 + pc_7 + pc_8 + pc_9 + pc_10 + ancestry + s(age_centered,by=prs_qtile,k=5)
} else {
    score ~ sex + education + apoe2dos + apoe4dos + pc_1 + pc_2 + pc_3 + pc_4 + pc_5 +
        pc_6 + pc_7 + pc_8 + pc_9 + pc_10 + s(age_centered,by=prs_qtile,k=4)
}
fit <- gamm4(form,random=~(1+age_centered|IDs),data=d,REML=TRUE)
model <- fit$mer
conv <- model@optinfo$conv
if (!identical(as.integer(conv$opt),0L) || length(conv$lme4$code)>0L)
    stop("Mixed-model optimization did not converge. Inspect covariate scaling and the random effects design.")
if (length(attr(getME(model,"X"),"col.dropped"))>0L)
    stop("Fixed effects were dropped. Check model rank and age support.")
beta <- coef(fit$gam)
se <- sqrt(diag(vcov(fit$gam)))
stopifnot(length(beta)==length(se),all(is.finite(beta)),all(is.finite(se)),all(se>0))
emit <- function(x,file) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
emit(data.frame(term=names(beta),estimate=unname(beta),se=unname(se)),"coefficients.tsv")
emit(data.frame(visits=nobs(model),participants=nlevels(d$IDs),log_likelihood=as.numeric(logLik(model)),
                residual_sd=sigma(model),singular=isSingular(model)),"fit.tsv")
vc <- as.data.frame(VarCorr(model))
emit(vc[c("grp","var1","var2","vcov","sdcor")],"variance.tsv")
emit(data.frame(R=as.character(getRversion()),gamm4=version_of("gamm4"),ggeffects=version_of("ggeffects"),
                lme4=version_of("lme4"),mgcv=version_of("mgcv"),insight=version_of("insight"),
                datawizard=version_of("datawizard")),"runtime.tsv")
grid <- seq(60,80,by=.5)
pred <- ggpredict(fit$gam,terms=list(age_centered=grid-center,prs_qtile=levels(d$prs_qtile)),ci_level=.95)
settings <- attr(pred,"constant.values")
stopifnot(length(settings)>0L,nrow(pred)==164L)
emit(data.frame(term=names(settings),value=vapply(settings,as.character,character(1))),"settings.tsv")
curves <- data.frame(age=pred$x+center,group=pred$group,estimate=pred$predicted,
                     se=pred$std.error,lower=pred$conf.low,upper=pred$conf.high)
emit(curves,"predictions.tsv")

# One vector panel per score group. Plot the fitted curves without a second smoothing step.
pdf("trajectory.pdf",width=9.6,height=6.5,title="Predicted scores by age and PRS group")
par(mfrow=c(2,2),mar=c(2.3,3.6,2.0,1.2),oma=c(3.3,2.0,4.4,.5),las=1,
    family="Helvetica",col.axis="#425568",col.lab="#253849",fg="#495968")
cols <- c("#146E79","#3D599C","#9A4D75","#B4561C")
labels <- c("At or below P10","Above P10 to P50","Above P50 to P90","Above P90")
for (i in 1:4) {
    line <- curves[curves$group==paste0("Q",i),]
    line <- line[order(line$age),]
    plot(line$age,line$estimate,type="n",bty="n",axes=FALSE,xlab="",ylab="",
         ylim=range(curves$lower,curves$upper))
    abline(h=axTicks(2),col="#E0E6E9")
    axis(1,at=seq(60,80,5),tick=FALSE,line=-.65)
    axis(2,tick=FALSE,line=-.55)
    polygon(c(line$age,rev(line$age)),c(line$lower,rev(line$upper)),
            col=adjustcolor(cols[i],alpha.f=.16),border=NA)
    lines(line$age,line$estimate,lwd=2.6,col=cols[i])
    title(main=labels[i],adj=0,col.main=cols[i],cex.main=1.04,line=.35)
}
mtext("Predicted score by age and polygenic risk group",3,outer=TRUE,adj=.05,line=2.4,
      font=2,cex=1.35,col="#183041")
mtext(paste0(if (paper) "Paper design" else "Archived example", "   /   ",nlevels(d$IDs),
             " participants   /   ",nrow(d)," visits   /   Pointwise 95% confidence intervals"),
      3,outer=TRUE,adj=.05,line=.8,col="#52687A",cex=.9)
mtext("Predicted score",2,las=0,outer=TRUE,cex=.95)
mtext("Age (years)",1,outer=TRUE,cex=.95,line=.6)
invisible(dev.off())
