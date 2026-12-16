/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

final class PlsRglmFit {
    private PlsRglmFit() {}

    static final String SCRIPT = """
        options(digits=17)
        args <- commandArgs(trailingOnly=TRUE)
        if (args[3] != "-") .libPaths(c(args[3],.libPaths()))
        if (!requireNamespace("plsRglm", quietly=TRUE) ||
            as.character(packageVersion("plsRglm")) != "1.7.1") {
          message("Expected plsRglm version 1.7.1 in the active R library")
          quit(status=3)
        }
        suppressPackageStartupMessages(library(plsRglm))
        options(warn=2)
        p <- as.integer(args[1])
        k <- as.integer(args[2])
        d <- as.matrix(read.table("numeric.tsv", sep="\\t", header=FALSE, colClasses="numeric"))
        n <- nrow(d)
        y <- d[,1]
        x <- d[,1+seq_len(p),drop=FALSE]
        covars <- d[,-seq_len(1+p),drop=FALSE]
        if (any(apply(x,2,sd)==0)) stop("Constant PRS column")
        if (qr(scale(x))$rank < k) stop("Insufficient independent PRS dimensions for requested path")
        fit <- plsRglm::plsRglm(y,x,nt=k,modele="pls-glm-logistic",scaleX=TRUE,verbose=FALSE)
        a <- as.numeric(fit$AIC)
        scores <- as.matrix(fit$tt)
        if (!isTRUE(fit$FinalModel$converged) || isTRUE(fit$FinalModel$boundary) ||
            length(a)!=k+1L || any(!is.finite(a)) || ncol(scores)!=k ||
            nrow(scores)!=n || any(!is.finite(scores))) stop("Incomplete or unstable PLS fit")
        selected <- which.min(a)-1L
        model <- function(z) {
          g <- glm(y ~ z, family=binomial(link="logit"))
          if (!g$converged || g$boundary || g$rank!=ncol(z)+1L ||
              any(!is.finite(coef(g)))) stop("Rank failure or unstable logistic fit")
          g
        }
        null <- model(covars)
        full <- if (selected) model(cbind(covars,scores[,seq_len(selected),drop=FALSE])) else null
        l0 <- as.numeric(logLik(null))
        l1 <- as.numeric(logLik(full))
        lr <- 2*(l1-l0)
        if (lr < -1e-8) stop("Nested likelihood decreased")
        lr <- max(lr,0)
        pv <- if (selected) pchisq(lr,selected,lower.tail=FALSE) else 1
        tab <- function(x,file,header=TRUE) {
          write.table(x,file,sep="\\t",quote=FALSE,col.names=header,row.names=FALSE)
        }
        tab(data.frame(components=0:k,aic=a),"aic.tsv")
        tab(scores,"components.raw",FALSE)
        tab(data.frame(n=n,components=selected,null_loglik=l0,full_loglik=l1,lr=lr,
                       df=selected,p_value=pv,partial_cox_snell_r2=-expm1(-lr/n)),"results.tsv")
        writeLines(c(R.version.string,paste("plsRglm",packageVersion("plsRglm"))),"versions.txt")
        """;
}
