a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==11L)
method <- a[1]
dest <- a[11]
options(digits=17, warn=1)
if (nzchar(a[10])) .libPaths(c(a[10], .libPaths()))
version <- if (method=="fractions") "1.33.11" else "1.24.0"
dependencies <- c("variancePartition","BiocParallel","limma","lme4")
if (method=="dream-counts") dependencies <- c(dependencies,"edgeR")
for (pkg in dependencies) {
    if (!requireNamespace(pkg,quietly=TRUE)) {
        message("Missing or unloadable package ",pkg,". Check the selected R library.")
        quit(status=3L)
    }
}
if (as.character(packageVersion("variancePartition"))!=version) {
    message("This method requires variancePartition ",version," in the selected R library.")
    quit(status=3L)
}
suppressPackageStartupMessages(library(variancePartition))
read_table <- function(path,id) {
    d <- read.delim(path,check.names=FALSE,quote="",comment.char="",fill=FALSE,
                    colClasses="character",na.strings=character(),row.names=NULL)
    if (ncol(d)<2 || !nrow(d) || names(d)[1]!=id || any(!nzchar(names(d))) || anyDuplicated(names(d)) ||
        any(!nzchar(d[[1]])) || anyDuplicated(d[[1]])) stop("Invalid ",id," header, dimensions or identifiers in ",path)
    rownames(d) <- d[[1]]
    d[-1]
}
read_matrix <- function(path) {
    chars <- as.matrix(read_table(path,"feature"))
    v <- matrix(suppressWarnings(as.numeric(chars)),nrow(chars),dimnames=dimnames(chars))
    if (any(!is.finite(v) & !(chars %in% c("","NA","NaN")))) stop("Invalid numeric matrix entry in ",path)
    v
}
csv <- function(arg) if (nzchar(arg)) strsplit(arg,",",fixed=TRUE)[[1]] else character()
write_table <- function(x,name) write.table(x,file.path(dest,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write_matrix <- function(x,name) write_table(data.frame(feature=rownames(x),x,check.names=FALSE),name)

x <- read_matrix(a[2])
meta <- read_table(a[3],"sample")
if (!setequal(rownames(meta),colnames(x))) stop("Sample identifiers in matrix and metadata differ.")
meta <- meta[colnames(x),,drop=FALSE]
force_factors <- csv(a[6])
refs <- strsplit(csv(a[5]),"=",fixed=TRUE)
if (length(refs) && (any(lengths(refs)!=2L) || anyDuplicated(vapply(refs,"[","",1)))) stop("Use unique column=reference pairs.")
for (r in refs) force_factors <- union(force_factors,r[1])
if (!all(force_factors %in% names(meta))) stop("Unknown factor in metadata.")
for (nm in names(meta)) {
    values <- meta[[nm]]
    values[values %in% c("","NA")] <- NA_character_
    nums <- suppressWarnings(as.numeric(values))
    meta[[nm]] <- if (nm %in% force_factors || any(!is.na(values) & !is.finite(nums))) factor(values) else nums
}
for (r in refs) {
    if (!(r[2] %in% levels(meta[[r[1]]]))) stop("Unknown reference level for ",r[1])
    meta[[r[1]]] <- relevel(meta[[r[1]]],ref=r[2])
}

# Permit only model terms and transformations. Do not evaluate arbitrary R code supplied in a formula.
allowed <- list("~"=1L,"("=1L,"+"=1:2,"-"=1:2,"*"=2L,":"=2L,"|"=2L,scale=1L,log=1L,log2=1L)
check_term <- function(term) {
    if (is.symbol(term)) {
        if (!as.character(term) %in% names(meta) || as.character(term) %in% c(".","...")) stop("Unknown model variable.")
    } else if (is.call(term)) {
        if (!is.symbol(term[[1L]])) stop("Invalid model operation.")
        op <- as.character(term[[1L]])
        args <- as.list(term)[-1L]
        if (!op %in% names(allowed) || !length(args) || !length(args) %in% allowed[[op]] || !is.null(names(args)))
            stop("Unsupported model operation ",op)
        lapply(args,check_term)
    } else if (!(is.numeric(term) && length(term)==1L && is.finite(term))) stop("Invalid model term.")
    invisible(NULL)
}
expr <- parse(text=a[4],keep.source=FALSE)
if (length(expr)!=1L || !is.call(expr[[1]]) || !identical(expr[[1]][[1]],as.name("~"))) stop("Use a single right-hand model formula.")
check_term(expr[[1]])
form <- as.formula(expr[[1]])
allvars <- all.vars(form)
if (!length(allvars) || anyNA(meta[,allvars,drop=FALSE])) stop("Model variables must be present and complete. Subset samples explicitly.")
summary_warnings <- character()
record <- function(msg) summary_warnings <<- unique(c(summary_warnings,msg))
capture_warnings <- function(expr) withCallingHandlers(expr,warning=function(w) {
    if (length(summary_warnings)<20L) record(conditionMessage(w))
})

if (method=="fractions") {
    expr_obj <- x
    if (nzchar(a[7])) {
        w <- read_matrix(a[7])
        if (!setequal(rownames(w),rownames(x)) || !setequal(colnames(w),colnames(x))) stop("Weight identifiers differ.")
        w <- w[rownames(x),colnames(x),drop=FALSE]
        if (any(!is.finite(w) | w<=0)) stop("Provide finite positive weights.")
        expr_obj <- methods::new("EList",list(E=x,weights=w))
    }
    vp <- capture_warnings(fitExtractVarPartModel(expr_obj,form,meta,BPPARAM=BiocParallel::SerialParam()))
    if (!setequal(rownames(vp),rownames(x))) stop("Upstream omitted features. Inspect the R log and model specification.")
    tab <- as.data.frame(vp)[rownames(x),,drop=FALSE]
    if (any(!is.finite(as.matrix(tab)))) record("Some fractions are undefined. Check feature variation and the model design.")
    write_matrix(tab,"fractions.tsv")
} else {
    if (any(!is.finite(x)) || any(x<0) || any(colSums(x)<=0)) stop("Provide finite nonnegative raw counts and nonempty libraries.")
    terms <- csv(a[8])
    if (!length(terms) || any(!nzchar(terms)) || anyDuplicated(terms)) stop("Specify unique coefficient names.")
    dge <- edgeR::calcNormFactors(edgeR::DGEList(x,samples=meta))
    v <- capture_warnings(voomWithDreamWeights(dge,form,meta,span=as.numeric(a[9]),plot=FALSE,
                      save.plot=TRUE,quiet=TRUE,BPPARAM=BiocParallel::SerialParam()))
    fit <- capture_warnings(dream(v,form,meta,ddf="Satterthwaite",quiet=TRUE,BPPARAM=BiocParallel::SerialParam()))
    if (!all(terms %in% colnames(fit$coefficients)))
        stop("Unknown coefficient. Available names: ",paste(colnames(fit$coefficients),collapse=", "))
    tabs <- lapply(terms,function(term) {
        tt <- topTable(fit,coef=term,adjust.method="BH",number=Inf)
        if (!setequal(rownames(tt),rownames(x))) stop("The original model omitted features for ",term,". Inspect R.log.")
        tt <- tt[rownames(x),,drop=FALSE]
        if (any(!is.finite(tt$P.Value))) record(paste("Undefined tests for",term,". Inspect model fit, sample replication and counts."))
        data.frame(feature=rownames(tt),coefficient=term,tt,check.names=FALSE)
    })
    write_table(do.call(rbind,tabs),"coefficients.tsv")
    w <- v$weights
    dimnames(w) <- dimnames(v$E)
    write_matrix(w,"weights.tsv")
    write_table(data.frame(sample=rownames(dge$samples),library_size=dge$samples$lib.size,TMM=dge$samples$norm.factors),"libraries.tsv")
}
writeLines(capture.output(sessionInfo()),file.path(dest,"R-session.txt"))
if (length(summary_warnings)) writeLines(c("Review the upstream warnings in R.log before using the results.",summary_warnings),
                                         file.path(dest,"warnings.txt"))
