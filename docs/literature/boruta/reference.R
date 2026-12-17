# SPDX-License-Identifier: GPL-3.0-or-later
# Independent call on original names. Compare the full importance history and both decisions.
args <- commandArgs(trailingOnly=TRUE)
if (args[1]=="fixture") {
    set.seed(1)
    labels <- rep(c("no","yes"), each=75)
    z <- matrix(rnorm(150*8),150)
    for (i in 1:3) z[,i] <- z[,i]+c(2,.5,.35)[i]*as.integer(factor(labels))
    fields <- data.frame(id=paste0("row",1:150),response=labels,
                         apply(z,2,function(v) sprintf("%.17g",v)),check.names=FALSE)
    names(fields)[3:10] <- c("signal","effect","n1","n2","n3","n4","n5","keep")
    write.table(fields,args[2],sep="\t",row.names=FALSE,quote=FALSE)
    quit(status=0)
}
d <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE)
columns <- read.delim(args[2], check.names=FALSE, stringsAsFactors=FALSE)$feature
columns <- columns[columns %in% names(d)]
d <- na.omit(d[,c("id","response",columns)])
outcome <- d$response
if (args[3]=="classification") outcome <- factor(outcome, levels=unique(outcome))
library(Boruta)
set.seed(42)
model <- Boruta(d[,columns,drop=FALSE],outcome,maxRuns=as.integer(args[4]),num.threads=1L)
fixed <- if (args[5]=="true") TentativeRoughFix(model) else model
h <- model$ImpHistory[,c(columns,"shadowMax","shadowMean","shadowMin"),drop=FALSE]
scores <- apply(h[,columns,drop=FALSE],2,function(z) median(z[is.finite(z)]))
write.table(data.frame(feature=columns,original=model$finalDecision[columns],
                       final=fixed$finalDecision[columns],median=sprintf("%.17g",scores)),
            "reference.tsv",sep="\t",row.names=FALSE,quote=FALSE)
writeLines(apply(h,1,function(z) paste(sprintf("%.17g",z),collapse="\t")),"history.txt")
