args <- commandArgs(trailingOnly=TRUE)
stage <- args[1]; profile <- args[2]; out <- args[3]; work <- args[4]
legacy <- profile=="commot-receiver"
edition <- if (legacy) "1.0.1" else "1.16.0"
if (nzchar(args[5])) .libPaths(c(args[5],.libPaths()))
if (!requireNamespace("tradeSeq",quietly=TRUE) ||
    as.character(packageVersion("tradeSeq"))!=edition ||
    (legacy && !requireNamespace("clusterExperiment",quietly=TRUE))) {
    message("SKIPPED. Install tradeSeq ",edition," with its dependencies and use the matching Rscript.")
    quit(status=3L)
}
suppressPackageStartupMessages(library(tradeSeq))
options(warn=1,digits=17)
write.tab <- function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
open.text <- function(f) if (grepl("\\.gz$",f,ignore.case=TRUE)) gzfile(f,"rt") else file(f,"rt")
names.from <- function(f) {
    con <- open.text(f); on.exit(close(con))
    x <- readLines(con,warn=FALSE)
    if (!length(x) || any(!nzchar(x)) || anyDuplicated(x) || any(grepl("\t",x))) stop("Expected unique nonempty names, one per line: ",f)
    x
}
read.trajectory <- function(f,cells) {
    con <- open.text(f); on.exit(close(con))
    t <- read.delim(con,check.names=FALSE,quote="",comment.char="",colClasses=c("character"),na.strings=character())
    if (ncol(t)<2L || names(t)[1]!="cell" || any(!nzchar(names(t))) || anyDuplicated(names(t)) ||
        anyDuplicated(t[[1]]) || !setequal(t[[1]],cells)) stop("Trajectory table must contain every cell once with named lineage columns: ",f)
    x <- as.matrix(t[match(cells,t[[1]]),-1,drop=FALSE]); storage.mode(x) <- "double"; rownames(x) <- cells
    if (any(!is.finite(x))) stop("Provide finite pseudotimes (Slingshot na=FALSE) and weights.")
    x
}
named.frame <- function(x) data.frame(gene=rownames(x),x,check.names=FALSE,row.names=NULL)
set.seed(as.integer(args[6]))
if (stage=="fit") {
    genes <- names.from(args[8]); cells <- names.from(args[9])
    con <- open.text(args[7])
    X <- tryCatch(methods::as(Matrix::readMM(con),"CsparseMatrix"),finally=close(con))
    stopifnot(identical(dim(X),c(length(genes),length(cells))),length(X@x)>0L,all(is.finite(X@x)),all(X@x>=0))
    dimnames(X) <- list(genes,cells)
    time <- read.trajectory(args[10],cells); weights <- read.trajectory(args[11],cells)
    if (!identical(dimnames(time),dimnames(weights)) || any(weights<0) || any(rowSums(weights)<=0) || any(colSums(weights)<=0))
        stop("Lineage names must match, and each cell and lineage needs positive weight.")
    if (profile=="emergence" && ncol(time)!=3L) stop("Emergence requires the male mesenchymal, epithelial, female mesenchymal lineages in that order.")
    if (!profile %in% c("trajectory","emergence") && ncol(time)!=1L) stop("This profile requires a single spatial axis or receiver score.")
    if (!profile %in% c("trajectory","emergence") && any(weights!=1)) stop("The published single-axis profiles use unit weights.")
    if (any(Matrix::colSums(X)==0)) stop("Empty input cell library. Check the selected counts and cell names.")
    k <- as.integer(args[12])
    if (legacy) {
        fit <- fitGAM(counts=as.matrix(X),pseudotime=time[,1],cellWeights=weights[,1],nknots=k,verbose=FALSE)
        raw <- as.data.frame(associationTest(fit,global=FALSE,lineage=TRUE))
    } else {
        fit <- fitGAM(counts=X,pseudotime=time,cellWeights=weights,nknots=k,verbose=FALSE,parallel=FALSE)
        raw <- as.data.frame(associationTest(fit,lineages=profile %in% c("emergence","trajectory")))
    }
    stopifnot(identical(rownames(raw),genes))
    write.tab(named.frame(raw),file.path(out,"associations.tsv"))
    if (legacy) {
        raw$waldStat_1[is.nan(raw$waldStat_1)] <- 0
        raw$df_1[is.nan(raw$df_1)] <- 0
        raw$pvalue_1[is.nan(raw$pvalue_1)] <- 1
        write.tab(named.frame(raw),file.path(out,"receiver-statistics.tsv"))
    }
    convergence <- if (inherits(fit,"SingleCellExperiment")) SummarizedExperiment::rowData(fit)$tradeSeq$converged else NULL
    if (!is.null(convergence)) {
        write.tab(data.frame(gene=genes,converged=as.logical(convergence)),file.path(out,"convergence.tsv"))
        if (any(is.na(convergence) | !convergence)) warning("Some gene fits did not converge. Review convergence.tsv before interpreting associations.")
    }
    if (anyNA(raw)) warning("Some association statistics are missing. Inspect associations.tsv and the model diagnostics.")
    writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
    if (!profile %in% c("trajectory","emergence")) saveRDS(fit,file.path(work,"model.rds"))
} else {
    genes <- read.delim(file.path(out,"selected.tsv"),colClasses="character",check.names=FALSE,na.strings=character())$gene
    fit <- readRDS(file.path(work,"model.rds"))
    if (legacy && length(genes)<=2L) {
        warning("The published COMMOT helper omits smoothing with at most two selected genes. Inspect receiver-statistics.tsv.")
    } else if (length(genes)) {
        if (!legacy) {
            y <- predictSmooth(models=fit,gene=genes,nPoints=100,tidy=FALSE)
        } else {
            n <- min(50L,length(genes))
            params <- list(models=fit,nPoints=n,verbose=FALSE,genes=genes,k0s=4:5,alphas=c(0.1))
            if (n<50L) params <- c(params,list(nReducedDims=as.integer(n/2),minSizes=2))
            y <- do.call(clusterExpressionPatterns,params)$yhatScaled
        }
        write.tab(named.frame(as.data.frame(y)),file.path(out,if(legacy) "scaled-smoothers.tsv" else "smoothers.tsv"))
        if (legacy) {
            ids <- rownames(y)
            eligible <- !grepl("^(MT|RPL|HB|RPS)",ids)
            curves <- as.matrix(y)[eligible,,drop=FALSE]
            first <- curves[,1]; last <- curves[,ncol(curves)]
            missing <- !is.finite(first) | !is.finite(last)
            # The authors designate a smaller last value as negative and use the else branch for ties and NaN.
            direction <- ifelse((last < first) %in% TRUE,"negative","positive")
            stats <- read.delim(file.path(out,"receiver-statistics.tsv"),check.names=FALSE,na.strings="NA",
                                colClasses=c(gene="character"))
            idx <- match(rownames(curves),stats$gene)
            stopifnot(!anyNA(idx))
            write.tab(data.frame(gene=rownames(curves),direction=direction,first=first,last=last,
                      missing_endpoint=missing,waldStat=stats$waldStat_1[idx],pvalue=stats$pvalue_1[idx]),
                      file.path(out,"receiver-directions.tsv"))
            if (any(missing)) warning("Some curves have missing endpoints. Check missing_endpoint before interpreting positive calls.")
        }
    } else warning("No genes passed the specified study thresholds. Inspect associations.tsv.")
}
