/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Fixed R code. No formulas or identifiers from the input are interpolated as code. */
final class GrowthModelsR {
    private GrowthModelsR() {}

    static final String SCRIPT = """
            args <- commandArgs(TRUE)
            op <- args[1]
            pkg <- if (op == "mixture") "lcmm" else "lavaan"
            if (!requireNamespace(pkg, quietly=TRUE) || packageDescription(pkg)$Version != args[2])
                quit(status=3)
            suppressPackageStartupMessages(library(pkg, character.only=TRUE))
            options(warn=1, digits=17)
            set.seed(as.integer(args[3]))
            nRep <- as.integer(args[4])
            mat <- as.matrix(read.delim("matrix.tsv", header=FALSE, colClasses="numeric"))
            n <- nrow(mat)
            p <- ncol(mat)
            saveTSV <- function(x, file) {
                write.table(x, file, quote=FALSE, row.names=FALSE, sep="\\t")
            }
            if (op != "mediation") {
                times <- scan("times.txt", quiet=TRUE)
                stopifnot(length(times)==p)
                colnames(mat) <- paste0("wave", seq_len(p))
            }
            if (op == "mixture") {
                d <- data.frame(id=rep(seq_len(n), each=p), time=rep(times,n), y=c(t(mat)))
                d <- d[!is.na(d$y),]
                oneModel <- hlme(y~time, random=~1, subject="id", data=d)
                if (oneModel$conv != 1) stop("Single-class model failed to converge")
                attempts <- list()
                criteria <- list()
                probabilities <- list()
                curves <- list()
                for (k in seq_len(as.integer(args[5]))) {
                    best <- NULL
                    for (s in seq_len(if (k==1) 1L else nRep)) {
                        candidate <- tryCatch({
                            if (k==1) oneModel else if (s==1)
                                hlme(y~time, random=~1, mixture=~time, nwg=TRUE, subject="id", data=d, ng=k, B=oneModel)
                            else
                                hlme(y~time, random=~1, mixture=~time, nwg=TRUE, subject="id", data=d, ng=k, B=random(oneModel))
                        }, error=function(e) {message("Fit ",k," start ",s," failed. ",conditionMessage(e)); NULL})
                        code <- if (is.null(candidate)) -1 else candidate$conv
                        ok <- code==1 && candidate$ns==n && is.finite(candidate$loglik) && all(is.finite(candidate$best))
                        attempts[[length(attempts)+1]] <- data.frame(groups=k,start=s,convergence=code,
                            loglik=if(ok) candidate$loglik else NA_real_)
                        if (ok && (is.null(best) || best$loglik < candidate$loglik)) best <- candidate
                    }
                    if (is.null(best)) next
                    pp <- best$pprob
                    stopifnot(nrow(pp)==n, all(pp$id==seq_len(n)))
                    pr <- if (k==1) matrix(1,n,1) else as.matrix(pp[paste0("prob",seq_len(k))])
                    cl <- if(k==1) rep(1L,n) else pp$class
                    probabilities[[k]] <- data.frame(groups=k,row=rep(seq_len(n),each=k),assigned=rep(cl,each=k),
                                                     label=rep(seq_len(k),n),probability=c(t(pr)))
                    entropy <- if (k==1) 1 else 1+sum(pr[pr>0]*log(pr[pr>0]))/(n*log(k))
                    npar <- length(best$best)
                    criteria[[k]] <- data.frame(groups=k,parameters=npar,loglik=best$loglik,bic=best$BIC,
                        sabic=-2*best$loglik+npar*log((n+2)/24),entropy=entropy,
                        smallest=min(tabulate(cl,nbins=k)))
                    # The first k-1 coefficients belong to the class membership model.
                    curves[[k]] <- data.frame(groups=k,label=seq_len(k),
                        intercept=unname(best$best[k:(2*k-1)]),slope=unname(best$best[(2*k):(3*k-1)]))
                }
                saveTSV(do.call(rbind,attempts),"starts.tsv")
                saveTSV(do.call(rbind,criteria),"criteria.tsv")
                saveTSV(do.call(rbind,probabilities),"posterior.tsv")
                saveTSV(do.call(rbind,curves),"curves.tsv")
            } else {
                if (op=="growth") {
                    names <- colnames(mat)
                    factors <- c(paste("i =~",paste(paste0("1*",names),collapse=" + ")),
                                 paste("s =~",paste(sprintf("%.17g*%s",times,names),collapse=" + ")))
                    fit <- growth(paste(factors, collapse="\\n"), data=as.data.frame(mat), missing="fiml")
                } else {
                    adjust <- if (p>3) paste0("cov",seq_len(p-3)) else character()
                    colnames(mat) <- c("outcome","exposure","mediator",adjust)
                    if (qr(cbind(1,mat))$rank != p+1L) stop("Collinear variables. Check exposure, mediator, covariates and outcome")
                    model <- c(paste("mediator ~",paste(c("a*exposure",adjust),collapse=" + ")),
                               paste("outcome ~",paste(c("b*mediator","direct*exposure",adjust),collapse=" + ")),
                               "indirect := a*b", "total := direct + a*b")
                    fit <- sem(paste(model,collapse="\\n"), data=as.data.frame(mat), se="bootstrap", bootstrap=nRep)
                }
                stopifnot(lavInspect(fit,"converged"), lavInspect(fit,"post.check"), lavInspect(fit,"nobs")==n)
                pe <- parameterEstimates(fit, standardized=TRUE, boot.ci.type="perc")
                if (op=="growth") {
                    pe <- subset(pe, op=="~1" & lhs %in% c("i","s"))
                    term <- ifelse(pe$lhs=="i","intercept","slope")
                    fm <- fitMeasures(fit, c("logl","bic","chisq","df"))
                    saveTSV(data.frame(loglik=fm[[1]],bic=fm[[2]],chisq=fm[[3]],df=fm[[4]]),"fit.tsv")
                } else {
                    boot <- lavInspect(fit,"boot")
                    if (nrow(boot)!=nRep || !all(is.finite(boot)) ||
                            length(attr(boot,"error.idx")) || length(attr(boot,"nonadmissible")))
                        stop("Failed or inadmissible bootstrap draws. Check covariates, class counts and sample size")
                    pe <- subset(pe,label %in% c("a","b","direct","indirect","total"))
                    term <- pe$label
                }
                saveTSV(data.frame(term=term,estimate=pe$est,se=pe$se,z=pe$z,p=pe$pvalue,
                    lower=pe$ci.lower,upper=pe$ci.upper,standardized=pe$std.all),"results.tsv")
            }
            writeLines(c(op, pkg, packageDescription(pkg)$Version, R.version.string, as.character(n)), "receipt.txt")
            """;
}
