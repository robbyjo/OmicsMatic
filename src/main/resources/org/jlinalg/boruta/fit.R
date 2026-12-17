# SPDX-License-Identifier: GPL-3.0-or-later
for (pkg in c("Boruta", "ranger")) {
    if (!requireNamespace(pkg, quietly=TRUE)) {
        message("Install R package ", pkg, " and its dependencies in the selected R library")
        quit(status=3)
    }
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
x <- read.delim("train.tsv", check.names=FALSE, stringsAsFactors=FALSE, quote="",
                colClasses=c("character","character",rep("numeric",as.integer(args[5]))))
y <- if (args[1]=="classification") factor(x$response, levels=unique(x$response)) else as.numeric(x$response)
x <- x[, -(1:2), drop=FALSE]
set.seed(as.integer(args[2]))
fit <- Boruta::Boruta(x, y, maxRuns=as.integer(args[3]), holdHistory=TRUE, num.threads=1L)
before <- fit$finalDecision
if (args[4]=="true" && any(before=="Tentative")) fit <- Boruta::TentativeRoughFix(fit)
h <- fit$ImpHistory[,c(names(x),"shadowMax","shadowMean","shadowMin"),drop=FALSE]
stopifnot(identical(names(before), names(x)), identical(names(fit$finalDecision),names(x)))
write.table(data.frame(feature=names(x), original=before, final=fit$finalDecision),
            file="decisions.tsv", sep="\t", quote=FALSE, row.names=FALSE)
# Round-trip all finite doubles, including values used for the median.
lines <- apply(h,1,function(row) paste(ifelse(row == -Inf,"-Inf",sprintf("%.17g",row)),collapse="\t"))
writeLines(c(paste(c("run",colnames(h)),collapse="\t"),
             paste(seq_len(nrow(h)),lines,sep="\t")), "history.tsv")
writeLines(paste(getRversion(),packageVersion("Boruta"),packageVersion("ranger"),sep="\t"),
           "versions.txt")
