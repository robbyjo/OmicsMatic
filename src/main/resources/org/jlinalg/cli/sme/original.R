# SPDX-License-Identifier: GPL-3.0-or-later
a <- commandArgs(trailingOnly=TRUE)
lib <- a[1]
package <- if (a[2] == "0.0.1") "sme" else "smer"
if (nzchar(lib)) .libPaths(c(lib,.libPaths()))
tryCatch({
    if (nzchar(lib) && !dir.exists(file.path(lib,package))) stop("No ",package," installation in ",lib)
    loadNamespace(package)
    ver <- as.character(packageVersion(package))
    if (ver != a[2]) stop("Expected ",a[2],"; installed ",ver)
},error=function(e){message("Original SME prerequisite: ",conditionMessage(e));quit(status=3L)})
run <- function() {
    stage <- a[3]
    out <- a[4]
    indices <- scan(file.path(stage,"focal.txt"),what=integer(),quiet=TRUE)
    args <- list(plink_file=file.path(stage,"panel"),pheno_file=file.path(stage,"phenotype.txt"),
                 mask_file=a[5],gxg_indices=indices,n_randvecs=as.integer(a[6]),n_blocks=as.integer(a[7]),
                 n_threads=as.integer(a[8]),rand_seed=as.integer(a[9]),gxg_h5_group=a[10],ld_h5_group=a[11])
    if (a[12] != "auto") args$chunk_size <- as.integer(a[12])
    notes <- character()
    fit <- withCallingHandlers(do.call(getExportedValue(package,"sme"),args),
                  warning=function(w){notes <<- unique(c(notes,conditionMessage(w)));invokeRestart("muffleWarning")})
    expected <- c("id","index","chromosome","position","p","pve","vc","se")
    focal <- as.data.frame(fit$summary)
    if (!identical(names(focal),expected) || !identical(as.integer(focal$index),indices))
        stop("Unexpected source result ordering, row count or schema")
    bim <- read.delim(file.path(stage,"panel.bim"),header=FALSE,colClasses="character",quote="",comment.char="",na.strings=NULL)
    # The upstream read.delim can coerce numeric-looking IDs and chromosomes; the BIM ordinal is authoritative.
    if (any(as.character(focal$id) != bim[indices,2]) || any(as.character(focal$chromosome) != bim[indices,1]))
        notes <- c(notes,"Restored the exact original BIM labels by the verified focal index after upstream numeric coercion.")
    source_ids <- as.character(focal$id)
    focal$id <- bim[indices,2]
    focal$chromosome <- bim[indices,1]
    options(digits=17)
    write_tsv <- function(table,file) write.table(table,file.path(out,file),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
    write_tsv(focal,"results.tsv")
    components <- c("grm","gxg","error")
    rows <- nrow(focal)
    long <- data.frame(id=rep(focal$id,each=3),component=rep(components,times=rows),stringsAsFactors=FALSE)
    for (field in c(vc="vc_estimate",se="vc_se",pve="pve")) {
        table <- fit[[field]]
        if (nrow(table)!=3*rows || !identical(as.character(table$id),rep(source_ids,each=3)) ||
            !identical(as.character(table$component),long$component)) stop("Unexpected component field ",field)
        dest <- switch(field, vc_estimate="vc",vc_se="se",pve="pve")
        long[[dest]] <- table[[field]]
    }
    if (!identical(as.character(fit$p$id),source_ids) || !all(components %in% names(fit$p)))
        stop("Unexpected source component p-value matrix")
    long$p <- as.vector(t(as.matrix(fit$p[,components])))
    write_tsv(long,"components.tsv")
    invalid <- !is.finite(focal$p) | focal$p < 0 | focal$p > 1 | !is.finite(focal$se) | focal$se <= 0 |
               !is.finite(focal$vc) | !is.finite(focal$pve)
    if (any(invalid)) notes <- c(notes,paste(sum(invalid),"focal results contain an undefined, out-of-range or zero-uncertainty estimate. Review mask coverage, jackknife blocks, genotype variation and raw results before reporting."))
    if (any(focal$p == 0,na.rm=TRUE)) notes <- c(notes,"An upper-tail p-value rounded to zero in original R arithmetic; retain its variance component and standard error.")
    if (length(notes)) writeLines(gsub("[\r\n]+"," ",notes),file.path(out,"source-warnings.txt"))
    writeLines(paste(c("R","package","version","library"),c(R.version.string,package,ver,find.package(package)),sep="\t"),
               file.path(out,"runtime.tsv"))
}
tryCatch(run(),error=function(e){message("Original SME model: ",conditionMessage(e));quit(status=2L)})
