/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Only numeric sample values reach R. Labels are joined by validated ordinal in Java. */
final class RobustEqtlR {
    private RobustEqtlR() {}

    static final String SOURCE = """
            options(warn=1)
            args <- commandArgs(trailingOnly=TRUE)
            released <- args[1]=="released"
            packages <- if (released) c("sfsmisc","MASS") else c("robustbase","DEoptimR")
            for (pkg in packages) if (!requireNamespace(pkg, quietly=TRUE)) {
                message("Missing package or dependency of ",pkg)
                quit(status=3)
            }
            versions <- vapply(packages, function(x) as.character(packageVersion(x)), "")
            expected <- if (released) "1.1.20" else "0.99.4.1"
            if (versions[1] != expected) {
                message("Found ",packages[1]," ",versions[1],", expected ", expected)
                quit(status=3)
            }
            if (released) suppressPackageStartupMessages(library(MASS))
            dat <- read.delim("data.tsv", header=FALSE, colClasses="numeric")
            if (!released) set.seed(as.integer(args[2]))
            response <- lapply(1:4, function(f) {
                train <- dat[dat[[1]] != f,,drop=FALSE]
                do.call(rbind, lapply(seq_len(ncol(train)-2L), function(j) {
                    d <- data.frame(y_train=train[[2]], snp_value=train[[j+2L]])
                    model <- if (released) MASS::rlm(y_train~snp_value, data=d) else
                                           robustbase::lmrob(y_train~snp_value, data=d)
                    scale <- if (released) model$s else model$scale
                    if (!isTRUE(model$converged) || !is.finite(scale) || scale<=0)
                        stop("Nonconverged or degenerate fit at retained variant ",j,", held-out fold ",f)
                    cf <- summary(model)$coefficients["snp_value",]
                    if (released) {
                        test <- sfsmisc::f.robftest(model,var="snp_value")
                        stat <- test$statistic
                        p <- test$p.value
                    } else {
                        stat <- cf[3]
                        p <- cf[4]
                    }
                    c(j,f,nrow(train),cf[1:3],stat,p)
                }))
            })
            ans <- do.call(rbind,response)
            cat("index\\tfold\\tn\\tbeta\\tse\\tt\\tstat\\tp\\n", file="fits.tsv")
            write.table(matrix(sprintf("%.17g",ans),ncol=8),file="fits.tsv",append=TRUE,quote=FALSE,
                        sep="\\t",col.names=FALSE,row.names=FALSE)
            writeLines(c(R.version.string,paste(packages,versions)), "runtime.txt")
            """;
}
