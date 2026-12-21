# SPDX-License-Identifier: GPL-3.0-or-later
# Run in an empty directory through compare.py. Never installs packages.
args <- commandArgs(TRUE)
library(r2redux, lib.loc=args[1])
stopifnot(as.character(packageVersion("r2redux", lib.loc=args[1])) == args[2])
options(digits=17)
save.table <- function(d, name) write.table(d, name, row.names=FALSE, quote=FALSE, sep="\t")
emit <- function(key, obj) {
    v <- unlist(obj)
    stopifnot(is.numeric(v), all(is.finite(v)), !anyDuplicated(names(v)))
    save.table(data.frame(statistic=names(v), value=sprintf("%.17g", v)), paste0(key,".ref"))
}
# Evaluate the same aligned data with each CRAN version. The first predictor is negative.
if (args[2] == "1.0.18") {
    x <- data.frame(y=dat2[,1], a=-dat2[,2], b=dat2[,3])
    if (cor(x$y,x$a)>0) x$a <- -x$a
    save.table(x,"paired.tsv")
}
x <- read.delim("paired.tsv")
n <- nrow(x)
emit("r2_var", r2_var(x,1,n))
emit("r2_diff", r2_diff(x,1,2,n))
emit("r_diff", r_diff(x,1,2,n))
emit("r2_beta_var", r2_beta_var(x,1,2,n))
emit("r2_enrich_beta", r2_enrich_beta(x,1,2,n,.5))
if (args[2] != "1.0.18") quit(save="no")
emit("nested", r2_diff(x,1:2,2,n))
emit("reversed", r2_diff(x,2,1,n+53))
emit("reverse_signed", r_diff(x,2,1,n+53))
save.table(data.frame(y=dat1[,1],a=dat1[,2],b=dat1[,5],c=dat1[,8]),"multi.tsv")
d <- read.delim("multi.tsv")
emit("multi",r2_var(d,1:3,nrow(d)+53))
set.seed(3402)
a <- rnorm(160)
b <- .2*a+rnorm(160)
s <- data.frame(id=sprintf("ID%03d",1:160),a=a,b=b,y=.3*a-.12*b+rnorm(160),
                binary=1+rbinom(160,1,plogis(.22*a-.1*b)),split=rep(c("validation","test"),80))
s$y[c(1,8)] <- -9
save.table(s,"study.tsv")
s <- read.delim("study.tsv")
model <- function(z, binary) {
    y <- if (binary) z$binary-1 else z$y
    f <- function(form) if (binary) glm(form,data=z,family=binomial()) else lm(form,data=z)
    z$y <- y
    full <- f(y~a+b)
    p <- function(r) pchisq(2*(as.numeric(logLik(full))-as.numeric(logLik(r))),1,lower.tail=FALSE)
    c(r2redux_p=r_diff(z[,c("y","a","b")],1,2,nrow(z))$r_based_p,
      LRT_p_PRS1=p(f(y~a)), LRT_p_PRS2=p(f(y~b)))
}
emit("binary",model(s,TRUE))
emit("quantitative",model(subset(s,y!=-9),FALSE))
s$a <- as.vector(scale(s$a))
s$b <- as.vector(scale(s$b))
s <- subset(s,y!=-9)
s$y <- as.vector(scale(s$y))
fit <- lm(y~a+b-1,data=subset(s,split=="validation"))
test <- subset(s,split=="test")
pred <- predict(fit,newdata=test)
emit("coefficients",setNames(coef(fit),c("first","second")))
emit("predictions",setNames(pred,test$id))
emit("combined",r2_var(cbind(pred,test$y),1,nrow(test)))
emit("correlation",c(correlation=cor(pred,test$y),corr_p=cor.test(pred,test$y)$p.value))
# Direct reference calculation for the two printed R048 height estimates.
for (i in 1:2) {
    s <- c(.121579575077633,.12179149440545)[i]
    nv <- 250629
    scale <- (1-s)^2/nv
    lambda <- s/scale
    ci <- s+scale*(qchisq(c(.025,.975),1,ncp=lambda)-lambda-1)
    emit(paste0("height",i),c(lower_r2=ci[1],upper_r2=ci[2]))
}
