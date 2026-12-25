# SPDX-License-Identifier: GPL-3.0-or-later
# Exercise the P097 sample and trait dimensions on generated levels and eight test markers.
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
java <- normalizePath(args[1],mustWork=TRUE)
jar <- normalizePath(args[2],mustWork=TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
prep <- file.path(dirname(normalizePath(script,mustWork=TRUE)),"scale.R")
stopifnot(!file.exists(args[3]), file.exists(prep))
# The existing control generates the cohort and verifies every individual rank against R.
status <- system2(file.path(R.home("bin"),"Rscript"),
                  c("--vanilla",shQuote(prep),shQuote(jar),shQuote(args[3]),shQuote(java)))
stopifnot(status==0)
setwd(args[3])
options(digits=17)
set.seed(9708)
n <- 1260L
m <- 8L
k <- 1980L
cov <- c("age","sex",paste0("pc",1:10))
snps <- paste0("v",seq_len(m))
proteins <- paste0("protein",seq_len(k))
G <- matrix(rbinom(n*m,2,.27),n,m)
G[matrix(runif(n*m),n,m)<.035] <- NA_real_
write.table(data.frame(1,seq_len(n),0,0,1,-9),"panel.fam",row.names=FALSE,col.names=FALSE,quote=FALSE)
write.table(data.frame(1,snps,0,seq_len(m)*100,"A","G"),"panel.bim",row.names=FALSE,col.names=FALSE,quote=FALSE)
f <- file("panel.bed","wb")
writeBin(as.raw(c(108,27,1)),f)
for (j in seq_len(m)) {
    a <- matrix(c(3,2,0)[G[,j]+1],nrow=4)
    a[is.na(a)] <- 1
    writeBin(as.raw(a[1,]+4*a[2,]+16*a[3,]+64*a[4,]),f)
}
close(f)
status <- system2(java,c("-Xmx2g","-jar",shQuote(jar),"plink-tools","--task","quantitative",
    "--engine","native","--model","scan-all","--cohort","levels.tsv","--bfile","panel",
    "--genome-build","GRCh37","--covariates",paste(cov,collapse=","),"--missing","exclude",
    "--transform","log-residual-int","--rank-method","midpoint","--out","result","--no-log","--no-config"))
stopifnot(status==0)
for (file in c("transformed.tsv","covariates.tsv","traits.tsv"))
    stopifnot(unname(tools::md5sum(file.path("result",file)))==unname(tools::md5sum(file.path("prepared",file))))
read <- function(name) read.delim(name,check.names=FALSE,stringsAsFactors=FALSE)
raw <- read("levels.tsv")
x <- cbind(1,as.matrix(raw[cov]))
a <- read("result/results.tsv")
stopifnot(nrow(a)==k*m, identical(a$id,rep(snps,each=k)),identical(a$trait,rep(proteins,m)),
          nrow(read("result/issues.tsv"))==0,nrow(read("result/rounds.tsv"))==k,
          all(a$a1=="A"),all(a$a2=="G"),all(a$round==1))
errors <- c(beta=0,se=0,statistic=0,p=0)
for (i in seq_len(k)) {
    y <- log(raw[[proteins[i]]])
    keep <- is.finite(y)
    resid <- lm.fit(x[keep,],y[keep])$residuals
    y[keep] <- qnorm((rank(resid)-.5)/sum(keep))
    for (j in seq_len(m)) {
        present <- keep & is.finite(G[,j])
        fit <- lm.fit(cbind(1,G[present,j]),y[present])
        b <- fit$coefficients[2]
        se <- sqrt(chol2inv(qr.R(fit$qr))[2,2] * sum(fit$residuals^2)/fit$df.residual)
        t <- b/se
        p <- 2*pt(-abs(t),fit$df.residual)
        h <- (j-1)*k+i
        stopifnot(a$n[h]==sum(present),a$df[h]==fit$df.residual)
        errors <- pmax(errors,abs(c(a$beta[h]-b,a$se[h]-se,a$t[h]-t,a$p[h]-p)))
    }
}
print(errors)
stopifnot(max(errors)<1e-8)
write.table(data.frame(name=names(errors),max_absolute_error=unname(errors)),"wide.tsv",
            sep="\t",row.names=FALSE,quote=FALSE)
