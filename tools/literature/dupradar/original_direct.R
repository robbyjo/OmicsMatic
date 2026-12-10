# SPDX-License-Identifier: GPL-3.0-or-later
# Independent reference run: exported functions plus four ordinary Rsubread calls.
a <- commandArgs(TRUE)
stopifnot(length(a)==5L, a[4] %in% c("true","false"), !file.exists(a[5]))
bam <- normalizePath(a[1]); gtf <- normalizePath(a[2])
strand <- as.integer(a[3]); paired <- identical(a[4], "true")
dir.create(a[5], recursive=TRUE)
setwd(a[5])
options(digits=17)
save_tsv <- function(x, file) {
    for (name in names(x)) if (is.numeric(x[[name]])) {
        val <- x[[name]]
        x[[name]] <- as.character(val)
        finite <- is.finite(val)
        x[[name]][finite] <- formatC(val[finite], digits=17, format="g", flag="#")
    }
    write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
}
dm <- dupRadar::analyzeDuprates(bam,gtf,strand,paired,1)
save_tsv(dm,"rates.tsv")
cols <- c("allCountsMulti","filteredCountsMulti","allCounts","filteredCounts")
fc <- list()
for (k in seq_along(cols)) {
    fc[[k]] <- Rsubread::featureCounts(files=bam, annot.ext=gtf, isGTFAnnotationFile=TRUE,
                nthreads=1, isPairedEnd=paired, strandSpecific=strand,
                countMultiMappingReads=k<=2, ignoreDup=k%%2==0)
    stopifnot(identical(rownames(fc[[k]]$counts),as.character(dm$ID)),
              all(fc[[k]]$counts[,1L]==dm[[cols[k]]]))
}
counts <- data.frame(ID=dm$ID,geneLength=dm$geneLength)
for(k in seq_along(cols)) counts[[cols[k]]] <- fc[[k]]$counts[,1L]
write.table(counts,"counts.tsv",sep="\t",row.names=FALSE,quote=FALSE)
assignment <- data.frame(status=fc[[1]]$stat$Status)
mapped <- numeric(length(fc))
for (k in seq_along(fc)) {
    t <- fc[[k]]$stat
    stopifnot(identical(t$Status,assignment$status))
    assignment[[cols[k]]] <- t[,2L]
    mapped[k] <- sum(t[,2L])-t[t$Status=="Unassigned_Unmapped",2L]
}
write.table(assignment,"assignment.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(mode=cols,mapped=mapped), "denominators.tsv",sep="\t",quote=FALSE,row.names=FALSE)
fit <- try(dupRadar::duprateExpFit(dm), silent=TRUE)
fit_ok <- !inherits(fit,"try-error") && isTRUE(fit$glm$converged) && fit$glm$rank==2 && all(is.finite(coef(fit$glm)))
if (fit_ok) {
    cf <- coef(fit$glm)
    save_tsv(data.frame(term=names(cf),coefficient=unname(cf),exponentiated=unname(c(fit$intercept,fit$slope)),
        observations=nobs(fit$glm),residual_df=df.residual(fit$glm),deviance=deviance(fit$glm),
        iterations=fit$glm$iter,converged=fit$glm$converged),"fit.tsv")
}
png("direct-plot.png",width=1000,height=800,res=120)
plot_result <- try(dupRadar::duprateExpDensPlot(dm),silent=TRUE)
dev.off()
plot_ok <- !inherits(plot_result,"try-error")
if (!plot_ok) unlink("direct-plot.png")
write.table(data.frame(fit_ok=fit_ok,plot_ok=plot_ok,genes=nrow(dm),unique_counts=sum(dm$allCounts),
    multi_counts=sum(dm$allCountsMulti),unique_duplicates=sum(dm$dupsPerId),multi_duplicates=sum(dm$dupsPerIdMulti)),
    "status.tsv",sep="\t",quote=FALSE,row.names=FALSE)
