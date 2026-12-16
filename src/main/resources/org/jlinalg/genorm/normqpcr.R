# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
op <- args[[1]]; scale <- args[[2]]; out <- args[[3]]; version <- args[[4]]
if (length(args) == 7L) .libPaths(c(args[[7]], .libPaths()))
if (!requireNamespace("NormqPCR", quietly=TRUE) ||
    as.character(utils::packageVersion("NormqPCR")) != version) {
    cat("Install Bioconductor NormqPCR ", version, " and its dependencies, and supply --r-library. See docs/literature/genorm/ORIGINAL.md\n", sep="")
    quit(status=3L)
}
write_tsv <- function(name, value) {
    utils::write.table(value, file=file.path(out,name), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
numeric_text <- function(x) {
    s <- sprintf("%.17g", x)
    s[is.na(x)] <- "NA"
    s
}
main <- function() {
    data <- utils::read.delim(args[[5]], header=TRUE, sep="\t", colClasses="character", check.names=FALSE,
        comment.char="", quote="", na.strings=NULL, strip.white=FALSE, fill=FALSE, blank.lines.skip=FALSE, row.names=NULL)
    names(data)[1] <- sub("^\ufeff", "", names(data)[1])
    nm <- names(data)
    if (length(nm)<2L || nm[[1]] != "sample_id" || anyDuplicated(nm) || any(!nzchar(trimws(nm))))
        stop("Expected a sample_id header and distinct named assay columns")
    ids <- data[[1]]
    if (length(ids)<1L || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) stop("Provide unique nonblank sample IDs")
    genes <- nm[-1]
    a <- as.matrix(data[-1])
    missing <- a == "NA"
    v <- suppressWarnings(as.numeric(a))
    if (any(!as.vector(missing) & !is.finite(v))) stop("Assay values must be finite numbers or literal NA")
    x <- matrix(v,nrow=nrow(a),dimnames=list(ids,genes))
    if (nzchar(args[[6]])) {
        references <- readLines(args[[6]], warn=FALSE, encoding="UTF-8")
        if (length(references)>0) references[1] <- sub("^\ufeff","",references[1])
        if (!length(references) || any(!nzchar(trimws(references))) || anyDuplicated(references) ||
            any(!references %in% genes)) stop("Each reference list line must be a different input assay ID")
    } else references <- genes
    if (op=="rank-normqpcr") {
        if (nrow(x)<2L || length(references)<3L) stop("NormqPCR ranking needs at least two samples and three candidate genes")
        x <- x[,references,drop=FALSE]
        if (scale=="quantity" && any(x<=0,na.rm=TRUE)) stop("Supply positive linear quantities or choose log2-quantity")
        result <- NormqPCR::selectHKs(x,method="geNorm",minNrHKs=2,log=(scale=="log2-quantity"),
            Symbols=references,trace=FALSE,na.rm=TRUE)
        if (length(result$ranking)!=length(references) || !setequal(unname(result$ranking),references))
            stop("NormqPCR could not rank every candidate. Check pairwise sample coverage")
        write_tsv("ranking.tsv",data.frame(rank=names(result$ranking),gene=unname(result$ranking)))
        write_tsv("mean_m.tsv",data.frame(genes=names(result$meanM),mean_m=numeric_text(result$meanM)))
        write_tsv("variation.tsv",data.frame(comparison=names(result$variation),variation=numeric_text(result$variation)))
        if (any(!is.finite(c(result$meanM,result$variation))))
            cat("WARNING. NormqPCR returned undefined stability or pairwise variation. Inspect missing observations and sample counts.\n")
    } else {
        if (scale=="geometric" && any(x[,references,drop=FALSE]<0,na.rm=TRUE))
            stop("Geometric reference Cq cannot use negative reference readings")
        # deltaCq sanitizes incoming HK gene names internally. Use bijective keys and restore original labels.
        keys <- sprintf("genormAssay%d",seq_along(genes))
        colnames(x) <- keys
        batch <- methods::new("qPCRBatch",exprs=t(x))
        fit <- NormqPCR::deltaCq(batch,hkgs=keys[match(references,genes)],calc=if (scale=="arithmetic") "arith" else "geom")
        y <- t(Biobase::exprs(fit))
        if (!identical(dim(y),dim(x))) stop("NormqPCR returned incompatible Cq dimensions")
        output <- data.frame(sample_id=ids,check.names=FALSE)
        for (j in seq_along(genes)) output[[genes[j]]] <- numeric_text(y[,j])
        write_tsv("delta_cq.tsv",output)
        if (any(!is.finite(y))) cat("WARNING. NormqPCR returned undefined delta Cq values. Review reference and target readings.\n")
    }
    write_tsv("runtime.tsv",data.frame(package=c("R","NormqPCR","ReadqPCR","Biobase","qpcR"),
        version=c(as.character(getRversion()),vapply(c("NormqPCR","ReadqPCR","Biobase","qpcR"),
                 function(x) as.character(utils::packageVersion(x)),character(1)))))
}
tryCatch(withCallingHandlers(main(),warning=function(w) {
    cat("WARNING. ",conditionMessage(w),"\n",sep="");invokeRestart("muffleWarning")
}),error=function(e) {cat(conditionMessage(e),"\n",sep="");quit(status=2L)})
