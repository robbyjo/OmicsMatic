# SPDX-License-Identifier: GPL-3.0-or-later
# Synthetic size check with the sample and protein dimensions of P097.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2 || length(args) > 3) stop("Supply JAR NEW_DIRECTORY [JAVA]")
jar <- normalizePath(args[1], mustWork=TRUE)
java <- if (length(args)==3) normalizePath(args[3], mustWork=TRUE) else Sys.which("java")
if (!nzchar(java)) stop("SKIP3. Install a permitted JDK or supply the java path")
if (!dir.create(args[2], recursive=FALSE)) stop("Choose a new output directory")
setwd(args[2])
options(digits=17)
set.seed(9701260)
n <- 1260L
m <- 1980L
cov <- data.frame(age=sample(35:80,n,replace=TRUE), sex=rbinom(n,1,0.5))
for (j in 1:10) cov[[paste0("pc",j)]] <- rnorm(n)
x <- cbind(intercept=1,as.matrix(cov))
z <- matrix(rnorm(n*m),n,m) + x %*% matrix(rnorm(ncol(x)*m,0,0.02),ncol(x),m)
z[matrix(runif(n*m),n,m) < 0.07] <- NA_real_
names <- paste0("protein",seq_len(m))
colnames(z) <- names
input <- data.frame(fid=1L,iid=seq_len(n),cov,exp(z),check.names=FALSE)
write.table(input,"levels.tsv",row.names=FALSE,quote=FALSE,sep="\t")
cmd <- c("-Xmx768m","-jar",shQuote(jar),"plink-tools","--task","quantitative","--engine","native",
         "--cohort","levels.tsv","--covariates",paste(colnames(cov),collapse=","),
         "--model","prepare","--transform","log-residual-int","--rank-method","midpoint",
         "--missing","exclude","--out","prepared")
exit <- system2(java,cmd,stdout="stdout.log",stderr="stderr.log")
if (exit != 0) stop(paste(readLines("stderr.log"),collapse="\n"))
stopifnot(any(grepl("WARNING",readLines("stderr.log"))))
out <- read.delim("prepared/transformed.tsv",check.names=FALSE)
effects <- read.delim("prepared/covariates.tsv",check.names=FALSE)
counts <- read.delim("prepared/traits.tsv",check.names=FALSE)
stopifnot(identical(out$iid,seq_len(n)), all(out$fid==1), identical(colnames(out)[-(1:2)],names),
          identical(counts$trait,names), all(counts$status=="OK"), nrow(effects)==m*12)
# Read the formatted inputs back so both programs see exactly the same decimal data.
raw <- read.delim("levels.tsv",check.names=FALSE)
x <- cbind(1,as.matrix(raw[colnames(cov)]))
maximum <- c(beta=0,se=0,t=0,p=0,rank_score=0)
for (j in seq_len(m)) {
    y <- log(raw[[names[j]]])
    keep <- is.finite(y)
    fit <- lm.fit(x[keep,,drop=FALSE],y[keep])
    beta <- fit$coefficients[-1]
    se <- sqrt(diag(chol2inv(qr.R(fit$qr))) * sum(fit$residuals^2)/fit$df.residual)[-1]
    t <- beta/se
    p <- 2*pt(-abs(t),fit$df.residual)
    obs <- effects[12*(j-1)+1:12,]
    scores <- out[[names[j]]]
    expected <- qnorm((rank(fit$residuals,ties.method="average")-0.5)/sum(keep))
    stopifnot(fit$rank==13, all(fit$qr$pivot==1:13), all(obs$trait==names[j]),
              identical(obs$term,colnames(cov)), all(obs$n==sum(keep)), all(obs$df==fit$df.residual),
              counts$complete[j]==sum(keep), counts$excluded[j]==sum(!keep),
              identical(is.na(scores), !keep))
    maximum <- pmax(maximum,c(max(abs(beta-obs$beta)),max(abs(se-obs$se)),max(abs(t-obs$t)),
                              max(abs(p-obs$p)),max(abs(expected-scores[keep]))))
}
stopifnot(all(is.finite(maximum)), max(maximum)<1e-8)
write.table(data.frame(samples=n,traits=m,estimates=nrow(effects),scores=sum(counts$complete),
                       excluded=sum(counts$excluded),as.list(maximum)), "validated.tsv",
            row.names=FALSE,quote=FALSE,sep="\t")
