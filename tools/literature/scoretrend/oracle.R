# SPDX-License-Identifier: GPL-3.0-or-later
# Independent R controls for the R050 quantitative trait workflow.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
refs <- normalizePath(args[1], mustWork=TRUE)
out <- normalizePath(args[2], mustWork=TRUE)
stopifnot(length(list.files(out, all.files=TRUE, no..=TRUE)) == 0L)
suppressPackageStartupMessages(library(quantreg))
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("quantreg") == "5.95", packageVersion("metafor") == "4.2-0")

# Verify the archive hash in compare.py first. Evaluate only these unaltered function
# definitions from Joel Mefford, doi:10.5281/zenodo.14187837 (CC BY 4.0).
wanted <- c("cqr", "qr.boot", "qr.maxmin", "mr", "doTrendTest")
for (expr in parse(file.path(refs, "qcr.analysis.ajhg.r"))) {
    if (identical(expr[[1]], as.name("<-")) && as.character(expr[[2]]) %in% wanted)
        eval(expr, envir=globalenv())
}
stopifnot(all(vapply(wanted, exists, logical(1), mode="function")))

emit <- function(data, name, names=TRUE) {
    data <- as.data.frame(data)
    for (i in seq_along(data)) {
        x <- data[[i]]
        if (is.double(x)) {
            stopifnot(all(is.finite(x)))
            data[[i]] <- sprintf("%.17g", x)
        }
    }
    write.table(data, file.path(out, name), row.names=FALSE, col.names=names, quote=FALSE, sep="\t")
}

set.seed(15092025)
n <- 512L
B <- 120L
m <- 256L
age <- runif(n, 40, 75)
sex <- rbinom(n,1,.5)
pc <- matrix(rnorm(10*n), ncol=10, dimnames=list(NULL,paste0("PC",1:10)))
u <- rnorm(n)
pgs <- u + 0.02*age + 0.4*sex + 0.2*pc[,1]
pheno <- 0.75*u + exp(0.35*u)*rnorm(n) + 0.003*age^2 + 0.02*age*sex - 0.15*pc[,2]
dat <- data.frame(pheno,pgs,age,sex,pc)
emit(dat, "input.tsv")
dat$age2 <- age^2
dat$interaction <- age*sex

# Full sample, no trimming. Recreate the exact row draws independently of Java.
taus <- seq(.05,.95,.05)
seed <- 73L
run <- cqr(dat, trim=FALSE, nreps=B, bootstrap.ratio.mofn=m/n, verbose=FALSE, seed=seed)
stopifnot(run$boots$m == m, run$boots$n == n)
set.seed(seed)
draws <- t(replicate(B, sample(seq_len(n),m,replace=TRUE)))
emit(draws, "draws.tsv", FALSE)
d <- run$dat
emit(d[,c("pheno","pgs")], "adjusted.tsv")
beta <- unname(run$qr.mod$coefficients["pgs",])
ols <- unname(coef(lm(pheno ~ pgs, d))["pgs"])
slopes <- c(ols,beta)
ratios <- beta/ols
emit(data.frame(slope=slopes), "slopes.tsv")
emit(data.frame(ratio=ratios), "ratios.tsv")

# Check the archived relationship between raw row draws and the QR-only scaling.
raw <- t(apply(draws,1,function(ix) {
    sample <- d[ix,]
    c(coef(lm(pheno ~ pgs,sample))["pgs"],coef(rq(pheno ~ pgs, tau=taus, data=sample))["pgs",])
}))
shrink <- function(a) {
    center <- colMeans(a)
    sweep(sweep(a,2,center,"-")*sqrt(m/n),2,center,"+")
}
archived <- cbind(run$boots$betas.lm,run$boots$betas.qr)
stopifnot(max(abs(archived[,1]-raw[,1])) < 1e-10,
          max(abs(archived[,-1]-shrink(raw[,-1]))) < 1e-10)
for (method in c("paper","zenodo")) {
    if (method == "paper") {
        covB <- cov(raw)*m/n
        r <- raw[,-1]/raw[,1]
        covR <- cov(r)*m/n
        rd <- shrink(r)
    } else {
        covB <- cov(archived)
        rd <- archived[,-1]/archived[,1]
        covR <- cov(rd)
    }
    emit(covB, paste0(method,"-cov.tsv"))
    emit(covR, paste0(method,"-ratio-cov.tsv"))
    # plot.boots uses ceiling at the lower end and floor at the upper end.
    intervals <- t(apply(rd,2,function(x) sort(x)[c(ceiling(.025*B),floor(.975*B))]))
    emit(data.frame(lower=intervals[,1],upper=intervals[,2]), paste0(method,"-intervals.tsv"))
}

V <- cov(run$boots$betas.qr)
# The outer helper asks for 'prs' where the source fit labels its score 'pgs'.
failure <- tryCatch({doTrendTest(run); ""}, error=conditionMessage)
stopifnot(grepl("subscript out of bounds",failure,fixed=TRUE))
ref <- mr(taus, V, beta, V, V)
linear <- rma.mv(beta, V, mods=taus, method="ML")
quadratic <- rma.mv(beta, V, mods=cbind(taus,taus^2), method="ML")
stopifnot(abs(ref$linRes$linMRslope-linear$beta[2])<1e-10,
          abs(ref$quadRes$quadMRquad-quadratic$beta[3])<1e-10,
          abs(ref$linRes$linMRpval-linear$QMp)<1e-10,
          abs(ref$quadRes$quadMRpval-quadratic$QMp)<1e-10)
terms <- function(f) data.frame(beta=as.numeric(f$beta),se=f$se,p=f$pval,
                                loglik=as.numeric(logLik(f)),q=f$QE,qm=f$QM,qm_p=f$QMp)
emit(rbind(terms(linear),terms(quadratic)), "trends.tsv")
lr <- anova(quadratic,linear)
emit(data.frame(lr=lr$LRT,p=lr$pval), "comparison.tsv")
writeLines(failure,file.path(out,"wrapper.txt"))
