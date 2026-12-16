# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla compare.R /path/to/java /path/to/omicsmatic.jar NEW [mixture-only]
a <- commandArgs(TRUE)
stopifnot(length(a) %in% 3:4, !file.exists(a[3]), dir.create(a[3]))
java <- normalizePath(a[1])
jar <- normalizePath(a[2])
rs <- file.path(R.home("bin"), if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
setwd(a[3])
suppressPackageStartupMessages(library(lcmm))
release <- packageDescription("lcmm")$Version
stopifnot(release %in% c("2.1.0","2.2.1"))
cat(R.version.string,"lcmm",release,"\n")
run <- function(op, data, flags) {
    write.table(data,"input.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    status <- system2(java, c("-jar",shQuote(jar),"growth-models",op,"--rscript",shQuote(rs),
                              "--input","input.tsv","--out",op,flags,"--no-config","--no-log"))
    stopifnot(status==0)
    read.delim(file.path(op,"results.tsv"))
}
compare <- function(key, actual, expected, tolerance=1e-8) {
    stopifnot(length(actual)==length(expected),length(actual)>0)
    error <- max(abs(as.numeric(actual)-as.numeric(expected)))
    cat(key,length(actual),sprintf("%.17g",error),"\n")
    stopifnot(is.finite(error),error<tolerance)
}
set.seed(300)
n <- 150
id <- sprintf("P%03d", seq_len(n))
x <- rnorm(n)
u <- rnorm(n)
g <- as.integer(x+u>0)
v <- rnorm(n)
s <- rnorm(n,0,.7)
times <- c(0,1,2,4)
w <- sapply(times,function(t) 1+g*(6-2*t)+0.4*t + v*(1+0.35*g)+rnorm(n))
y <- sapply(times,function(t) 1 + x + (0.4 + s)*t +rnorm(n))
y[1,2] <- NA
z <- data.frame(id,outcome=0.4*x+g+v+rnorm(n),exposure=x,mediator=g,adjust=u)
visits <- c("--times","0,1,2,4")
got <- run("mixture",data.frame(id,w),c(visits,"--max-classes",2,"--starts",2,"--lcmm",release))
ref <- read.delim("input.tsv")
long <- data.frame(i=rep(seq_len(n),each=4),t=rep(times,n),value=c(t(as.matrix(ref[,-1]))))
baseFit <- hlme(value~t, random=~1, subject="i", data=long)
fit1 <- hlme(value~t, random=~1, mixture=~t, nwg=TRUE, ng=2, subject="i", data=long, B=baseFit)
set.seed(123)
fit2 <- hlme(value~t, random=~1, mixture=~t, nwg=TRUE, ng=2, subject="i", data=long, B=random(baseFit))
stopifnot(baseFit$conv==1,fit1$conv==1,fit2$conv==1)
best <- if (fit1$loglik >= fit2$loglik) fit1 else fit2
indices <- summarytable(baseFit,best,which=c("loglik","BIC","SABIC","entropy"),display=FALSE)
compare("criteria",as.matrix(got[,c("loglik","bic","sabic","entropy")]),indices)
stopifnot(got$groups[got$lowest_eligible_bic=="true"]==2,all(got$eligible=="true"))
p <- subset(read.delim("mixture/posterior.tsv"),groups==2)
stopifnot(identical(p$id,rep(id,each=2)))
compare("posterior",p$probability,c(t(as.matrix(best$pprob[,3:4]))))
compare("assignment",p$assigned,rep(best$pprob$class,each=2))
curves <- subset(read.delim("mixture/curves.tsv"),groups==2)
compare("class_means",curves$intercept[1]+curves$slope[1]*long$t,best$pred$pred_m1)
compare("class_means",curves$intercept[2]+curves$slope[2]*long$t,best$pred$pred_m2)
if (length(a)==3) {
    suppressPackageStartupMessages(library(lavaan))
    stopifnot(packageDescription("lavaan")$Version=="0.6-19")
    cat("lavaan",packageDescription("lavaan")$Version,"\n")
    got <- run("growth",data.frame(id,y),visits)
    ref <- read.delim("input.tsv")
    fit <- growth("i =~ 1*X1+1*X2+1*X3+1*X4
                   s =~ 0*X1+1*X2+2*X3+4*X4",data=ref[,-1],missing="fiml")
    effects <- subset(parameterEstimates(fit,standardized=TRUE),op=="~1" & lhs %in% c("i","s"))
    keys <- c("est","se","z","pvalue","ci.lower","ci.upper","std.all")
    compare("growth",as.matrix(got[,-1]),as.matrix(effects[,keys]))
    compare("growth_fit",unlist(read.delim("growth/fit.tsv")),fitMeasures(fit,c("logl","bic","chisq","df")))
    got <- run("mediation",z,c("--bootstrap",100))
    ref <- read.delim("input.tsv")
    set.seed(123)
    fit <- sem("mediator ~ a*exposure + adjust
                outcome ~ b*mediator + direct*exposure + adjust
                indirect := a*b
                total := direct + a*b",data=ref,se="bootstrap",bootstrap=100)
    paths <- parameterEstimates(fit,standardized=TRUE,boot.ci.type="perc")
    compare("mediation",as.matrix(got[,-1]),as.matrix(paths[match(got$term,paths$label),keys]))
    compare("bootstrap",nrow(lavInspect(fit,"boot")),100)
}
cat("PASS\n")
