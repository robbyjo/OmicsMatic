# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla reference.R NEWDIR
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,dir.create(args[1],recursive=TRUE))
setwd(args[1])
options(digits=17,warn=1)
suppressPackageStartupMessages({
    library(gamm4)
    library(ggeffects)
})
stopifnot(packageVersion("gamm4")=="0.2-6",packageVersion("ggeffects")=="2.0.0")
set.seed(129215)
n <- 220L
z <- data.frame(id=sprintf("P%03d",1:n),prs=round(rnorm(n),5),sex=sample(c("F","M"),n,TRUE),
 education=sample(8:22,n,TRUE),apoe2dos=rbinom(n,2,.08),apoe4dos=rbinom(n,2,.17),
 ancestry=sample(c("A","B","C"),n,TRUE),start=sample(60:68,n,TRUE),
 ri=rnorm(n,0,0.7),rs=rnorm(n,0,0.04))
for (i in 1:10) z[[paste0("pc_",i)]] <- round(rnorm(n),5)
z$prs[3] <- z$prs[1]
visits <- sample(3:5,n,TRUE)
d <- z[rep(1:n,visits),]
d$age <- d$start + (sequence(visits)-1)*3
d$score <- round(d$ri+0.25*(d$sex=="M")+0.14*(d$ancestry=="C")+0.025*d$education-
  0.3*d$apoe4dos-0.15*d$prs+(d$age-70)*(d$rs-.05-.04*d$prs)-0.007*(d$age-70)^2+rnorm(nrow(d),0,.35),7)
d <- d[,setdiff(names(d),c("ri","rs","start"))]
d <- d[sample(nrow(d)),]
excluded <- d[1:4,]
excluded$id <- paste0("X",1:4)
excluded$age[1:2] <- c(59,81)
excluded$score[3] <- NA_real_
raw <- rbind(d,excluded)
write.table(raw,"visits.tsv",sep="\t",quote=FALSE,row.names=FALSE)

# Match the released cut() and ggpredict() expressions independently of Java.
df <- read.delim("visits.tsv")
df <- subset(df,complete.cases(df) & age>=60 & age<=80)
df <- df[ave(df$age,df$id,FUN=function(x) length(unique(x)))>=2,]
stopifnot(nrow(df)==nrow(d))
df$sex <- factor(df$sex)
df$IDs <- factor(df$id)
df$ancestry <- factor(df$ancestry)
med <- median(df$age)
df$age_centered <- df$age-med
br <- quantile(df$prs,c(0,.1,.5,.9,1))
df$prs_qtile <- cut(df$prs,br,include.lowest=TRUE,labels=paste0("Q",1:4))
emit <- function(x,name) write.table(x,name,sep="\t",quote=FALSE,row.names=FALSE)
emit(df[c("id","age","age_centered","prs","prs_qtile","score")],"eligible.tsv")
emit(data.frame(median_age=med,p10=br[2],p50=br[3],p90=br[4]),"cuts.tsv")
decimal <- raw
decimal$apoe4dos <- 0.8*decimal$apoe4dos + 0.1
for (name in c("education","apoe2dos","apoe4dos")) decimal[[name]] <- sprintf("%.1f",decimal[[name]])
emit(decimal,"visits-decimal.tsv")
original <- df
for (profile in c("paper","archive","archive-decimal")) {
    df <- original
    if (profile=="archive-decimal") {
        for (name in c("education","apoe2dos","apoe4dos")) df[[name]] <- as.numeric(df[[name]])
        df$apoe4dos <- as.numeric(sprintf("%.1f",0.8*df$apoe4dos+0.1))
    }
    dir.create(profile)
    covars <- c("sex","education","apoe2dos","apoe4dos",paste0("pc_",1:10))
    basis <- 4L
    if (profile=="paper") {
        covars <- c(covars,"ancestry")
        basis <- 5L
    }
    formula <- as.formula(paste("score ~",paste(covars,collapse="+"),
                         sprintf("+s(age_centered,by=prs_qtile,k=%d)",basis)))
    m <- gamm4(formula,random=~(1+age_centered|IDs),data=df)
    stopifnot(m$mer@optinfo$conv$opt==0L)
    age <- seq(60,80,.5)-med
    pred <- ggpredict(m$gam,terms=c(paste0("age_centered [",min(age),":",max(age)," by=0.5]"),"prs_qtile"))
    stopifnot(nrow(pred)==164L)
    emit(data.frame(age=pred$x+med,group=pred$group,estimate=pred$predicted,se=pred$std.error,
                    lower=pred$conf.low,upper=pred$conf.high),file.path(profile,"predictions.tsv"))
    emit(data.frame(term=names(coef(m$gam)),estimate=coef(m$gam),se=sqrt(diag(vcov(m$gam)))),
         file.path(profile,"coefficients.tsv"))
    emit(as.data.frame(VarCorr(m$mer)),file.path(profile,"variance.tsv"))
    emit(data.frame(visits=nobs(m$mer),participants=nlevels(df$IDs),
         log_likelihood=as.numeric(logLik(m$mer)),residual_sd=sigma(m$mer),singular=isSingular(m$mer)),
         file.path(profile,"fit.tsv"))
    constants <- attr(pred,"constant.values")
    emit(data.frame(term=names(constants),value=vapply(constants,as.character,character(1))),
         file.path(profile,"settings.tsv"))
}
