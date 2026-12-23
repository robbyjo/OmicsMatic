# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check of regional selection and the two Gaussian fits on the supplied example.
arg <- commandArgs(trailingOnly=TRUE)
if(length(arg)) .libPaths(c(arg[1],.Library),include.site=FALSE)
library(susieR)
stopifnot(packageVersion("susieR")=="0.12.35")
options(digits=17)
read <- function(path) read.delim(path,check.names=FALSE,quote="",comment.char="")
write <- function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE)
variants <- read("example/variants.tsv")
ld <- as.matrix(read("example/ld.tsv")[,-1])
stopifnot(identical(colnames(ld),variants$variant_id))
z <- variants$beta/variants$se
set.seed(42)
chosen <- NULL
fits <- scans <- list()
for(l in 2:10) {
    fit <- susie_rss(z=z,R=ld,n=434646,L=l,coverage=.95,min_abs_corr=.1,max_iter=10000)
    a <- summary(fit)$vars
    a <- a[order(a$variable),,drop=FALSE]
    stopifnot(identical(as.integer(a$variable),seq_len(nrow(variants))))
    fits[[l-1]] <- data.frame(L=l,state=if(fit$converged)"OK" else "NONCONVERGED",
                              variant_id=variants$variant_id,cs=a$cs,pip=a$variable_prob)
    cs <- sort(unique(a$cs[a$cs>0]))
    lead <- vapply(cs,function(s) {
        idx <- which(a$cs==s)
        idx[which.max(a$variable_prob[idx])]
    },integer(1))
    maximum <- if(length(lead)<2) 0 else max((ld[lead,lead]^2)[upper.tri(ld[lead,lead])])
    accept <- length(lead)>0 && maximum<.25
    scans[[l-1]] <- data.frame(L=l,sets=length(cs),max_lead_r2=maximum,eligible=accept)
    if(accept) chosen <- list(L=l,lead=lead,cs=a$cs,pip=a$variable_prob)
}
write(do.call(rbind,fits),"ref-fits.tsv")
write(do.call(rbind,scans),"ref-scans.tsv")
stopifnot(!is.null(chosen))
d <- read("example/samples.tsv")
names(d) <- sub("@.*$","",names(d))
gaussianFit <- function(frame,idx) {
    leads <- variants$variant_id[idx]
    form <- reformulate(c(leads,"age","sex",paste0("pc",1:10)),"phenotype")
    f <- glm(form,data=frame,family=gaussian(),na.action=na.omit)
    b <- summary(f)$coefficients[leads,,drop=FALSE]
    data.frame(variant_id=leads,n=nobs(f),df=df.residual(f),beta=b[,1],se=b[,2],t=b[,3],p=b[,4])
}
decide <- function(m,l,b,p) {
    a <- abs(m)
    l>7.3 & p<5e-8 & sign(m)==sign(b) & abs(b)>a-.25*a & abs(b)<a+.25*a
}
for (case in c("regular","alias")) {
    frame <- d
    if (case=="alias") frame$pc10 <- frame$pc9
    idx <- chosen$lead
    initial <- gaussianFit(frame,idx)
    initial$keep <- decide(variants$beta[idx],variants$log10p[idx],initial$beta,initial$p)
    retained <- idx[initial$keep]
    final <- gaussianFit(frame,retained)
    write(initial,paste0(case,"-initial.tsv"))
    write(final,paste0(case,"-refit.tsv"))
}
test <- read("example/filter.tsv")
write(data.frame(variant_id=test$variant_id,keep=with(test,decide(beta,log10p,joint_beta,joint_p))),"ref-filter.tsv")
writeLines(c(R.version.string,vapply(c("susieR","matrixStats","Matrix","mixsqp","ggplot2"),
                function(x)paste(x,as.character(packageVersion(x))),character(1))),"versions.txt")
