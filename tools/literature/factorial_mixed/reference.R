# SPDX-License-Identifier: GPL-3.0-or-later
# Independent REML reference. The five workbook panels are anonymous column
# trajectories. The workbook does not identify the blocking animals.
suppressPackageStartupMessages(library(lmerTest))
stopifnot(requireNamespace("pbkrtest", quietly=TRUE))
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
root <- args[1L]
options(digits=17, scipen=15, contrasts=c("contr.sum","contr.poly"))
put <- function(x,path) write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
set.seed(2040151)
example <- function(key, a, b, g, block=FALSE, incomplete=FALSE) {
    x <- expand.grid(B=seq_len(b),A=seq_len(a),id=seq_len(g))
    id <- if (block) x$id else (x$A-1)*g+x$id
    y <- 5*rnorm(max(id))[id] + 2*x$A + x$B + 0.2*x$A*x$B + rnorm(nrow(x),sd=2)
    if (incomplete) y[seq(8,length(y),7)] <- NA
    dir.create(file.path(root,key))
    put(data.frame(subject=paste0("S",id), A=paste0("G",x$A), B=x$B, value=y),
        file.path(root,key,"input.tsv"))
}
example("balanced",2,4,8)
example("incomplete",3,5,9,incomplete=TRUE)
example("experiment",3,1,11,TRUE,TRUE)
example("single",1,4,14,incomplete=TRUE)

one <- function(key) {
    d <- file.path(root,key)
    raw <- read.delim(file.path(d,"input.tsv"), colClasses="character")
    a <- length(unique(raw$A))
    b <- length(unique(raw$B))
    p <- a*b
    i <- match(raw$A,unique(raw$A))
    j <- match(raw$B,unique(raw$B))
    raw$cell <- factor((i-1)*b+j, levels=seq_len(p))
    raw$value <- as.numeric(raw$value)
    fit <- lmer(value~0+cell+(1|subject),data=raw,REML=TRUE,
                control=lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-10)))
    stopifnot(length(fixef(fit))==p,!isSingular(fit))
    beta <- fixef(fit)
    cov <- as.matrix(vcov(fit))
    kr <- pbkrtest::vcovAdj(fit)
    put(data.frame(random=as.numeric(VarCorr(fit)[[1]]), residual=sigma(fit)^2,
                   logLik=as.numeric(logLik(fit))),file.path(d,"fit.tsv"))
    put(data.frame(estimate=beta,se=sqrt(diag(cov)),kr=sqrt(diag(as.matrix(kr)))),file.path(d,"cells.tsv"))
    # Equal margins and differences to the final level in each factor.
    contrast <- function(k) if (k>1) cbind(diag(k-1),-1) else matrix(0,0,1)
    A <- contrast(a)
    B <- contrast(b)
    H <- list(A=kronecker(A,matrix(1/b,1,b)),B=kronecker(matrix(1/a,1,a),B),
              interaction=kronecker(A,B))
    for (dd in c("Satterthwaite","Kenward-Roger")) {
        omnibus <- do.call(rbind,lapply(H,function(L) {
            if (nrow(L)==0) return(NULL)
            z <- contestMD(fit,L,ddf=dd)
            data.frame(num=z[["NumDF"]],den=z[["DenDF"]],F=z[["F value"]],p=z[["Pr(>F)"]])
        }))
        put(omnibus,file.path(d,paste0(dd,".tsv")))
        rows <- list()
        for (stratum in seq_len(if (a>1) b else 1L)) {
            k <- if (a>1) a else b
            for (pair in combn(k,2,simplify=FALSE)) {
                L <- numeric(p)
                L[if (a>1) (pair-1)*b+stratum else pair] <- c(1,-1)
                if (dd=="Kenward-Roger") {
                    df <- as.numeric(pbkrtest::Lb_ddf(matrix(L,1),cov,kr))
                    se <- sqrt(as.numeric(L %*% as.matrix(kr) %*% L))
                } else {
                    test <- contest1D(fit,L)
                    df <- test[["df"]]
                    se <- test[["Std. Error"]]
                }
                delta <- sum(L*beta)
                t <- delta/se
                critical <- qtukey(.95,k,df)/sqrt(2)
                rows[[length(rows)+1]] <- data.frame(difference=delta,se=se,df=df,t=t,
                    p=2*pt(-abs(t),df),adjusted=ptukey(sqrt(2)*abs(t),k,df,lower.tail=FALSE),
                    lower=delta-critical*se,upper=delta+critical*se)
            }
        }
        put(do.call(rbind,rows),file.path(d,paste0(dd,"-pairs.tsv")))
    }
    if (startsWith(key, "fig")) {
        visits <- unique(raw$B)
        observed <- do.call(rbind,lapply(visits,function(v) {
            parts <- lapply(unique(raw$A), function(g) na.omit(raw$value[raw$A==g & raw$B==v]))
            do.call(rbind,combn(a,2,simplify=FALSE,FUN=function(pair) {
                tt <- t.test(parts[[pair[1]]],parts[[pair[2]]],var.equal=FALSE)
                delta <- tt$estimate[1] - tt$estimate[2]
                df <- unname(tt$parameter)
                q <- sqrt(2)*abs(unname(tt$statistic))
                margin <- tt$stderr*qtukey(.95,a,df)/sqrt(2)
                data.frame(difference=unname(delta),se=tt$stderr,df=df,t=unname(tt$statistic),p=tt$p.value,
                           adjusted=ptukey(q,a,df,lower.tail=FALSE),lower=unname(delta)-margin,upper=unname(delta)+margin)
            }))
        }))
        put(observed,file.path(d,"observed-welch.tsv"))
    }
    cat(key,nobs(fit),length(beta),as.numeric(VarCorr(fit)[[1]]),sigma(fit)^2,"\n")
}
for (key in c("balanced","incomplete","experiment","single","fig1b","fig4a1","fig4a2","fig4d","fig4e")) one(key)
