# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript sensitivity.R INPUT_DIR NEW_TABLE [REPLICATE ...]
args <- commandArgs(TRUE)
stopifnot(length(args)>=2L,!file.exists(args[2]))
indices <- 1:50
if (length(args)>2L) {
    subset <- args[-(1:2)]
    stopifnot(!anyDuplicated(subset), all(subset %in% as.character(indices)))
    indices <- as.integer(subset)
}
library(betareg)
stopifnot(packageVersion("betareg")=="3.2-6")
options(digits=17)
d <- read.delim(file.path(args[1],"wgs.txt"))
d$Tissue <- relevel(factor(d$Tissue),"Cancer")
d$Patient <- relevel(factor(paste0("=",d$Patient)),"=C531")
out <- list()
for (i in indices) {
    ds <- read.delim(file.path(args[1],paste0("Burden_downsampled.",i,".txt")))
    ix <- match(d$Sample,ds$Sample)
    stopifnot(!anyNA(ix),!anyDuplicated(ds$Sample),!anyDuplicated(d$Sample),
              nrow(d)==495L,nrow(d)==nrow(ds),all(ds$TotalSNV>0))
    d$PropBurden <- (ds$SNVBurden/ds$TotalSNV)[ix]
    fit <- betareg(PropBurden ~ SampleType + Tissue + Patient + Escape + Purity,data=d)
    sm <- summary(fit)
    terms <- c("TissueAdenoma","SampleTypeGland","EscapeWeak","EscapeYes")
    co <- sm$coefficients[[1]][terms,,drop=FALSE]
    # Keep all contrasts. Independently test whether the authors' named lookup
    # contributes a value to their plotted vector on this release of betareg.
    plotted <- vapply(terms,function(term) {
        p <- sm$coefficients$mu[term,"Pr(>|z|)"]
        if (is.null(p)) return(NA_real_)
        stopifnot(length(p)==1L,p==co[term,4])
        p
    },numeric(1))
    message("Replicate ",i,", ",fit$dist,", converged ",fit$converged,
            ", named lookup returned ",sum(!is.na(plotted))," of 4 P values")
    out[[length(out)+1L]] <- data.frame(replicate=i,term=terms,estimate=co[,1],se=co[,2],z=co[,3],p=co[,4],
                           distribution=fit$dist,converged=fit$converged,
                           zeros=sum(d$PropBurden==0),ones=sum(d$PropBurden==1),
                           component=names(sm$coefficients)[1],named_lookup_p=plotted)
}
write.table(do.call(rbind,out),args[2],row.names=FALSE,quote=FALSE,sep="\t")
