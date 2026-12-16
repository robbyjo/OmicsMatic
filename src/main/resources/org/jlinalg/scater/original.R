# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
operation <- args[[1L]]
out <- args[[2L]]
settings <- setNames(as.list(args[seq(4L, length(args), by=2L)]), args[seq(3L, length(args), by=2L)])
if (!is.null(settings[["r-library"]])) .libPaths(c(settings[["r-library"]], .libPaths()))
skip <- function(message) {
    cat(message, "\n", file=stderr())
    quit(status=3L)
}
packages <- c("scater", "SingleCellExperiment", "SummarizedExperiment", "BiocSingular", "uwot")
for (p in packages) if (!requireNamespace(p, quietly=TRUE)) skip(paste("Install", p, "in the scater 1.34.0 R library."))
if (as.character(packageVersion("scater")) != "1.34.0") skip("Restore exact scater 1.34.0 using the documented Bioconductor 3.20 environment.")
options(digits=17L)
write_tsv <- function(data, file) write.table(data, file=file.path(out,file), sep="\t",
    row.names=FALSE, col.names=TRUE, quote=FALSE, na="NA", fileEncoding="UTF-8")
ids <- function(x, label) {
    if (is.null(x) || anyNA(x) || any(!nzchar(x)) || any(grepl("[\t\r\n]",x)))
        stop("Supply nonempty ", label, " names without tabs or newlines for the exported tables.")
    x
}
export_matrix <- function(x, label, prefix, names, file) {
    if (!is.matrix(x) || !ncol(x) || !nrow(x) || any(!is.finite(x)))
        stop("The original returned empty or nonfinite ", file, ". Inspect the assay, selected features and parameters.")
    id <- ids(names, label)
    tab <- data.frame(id, x, check.names=FALSE)
    names(tab) <- c(label,paste0(prefix,seq_len(ncol(x))))
    write_tsv(tab, file)
}
main <- function() {
    opt <- function(key, fallback=NULL) if (is.null(settings[[key]])) fallback else settings[[key]]
    sce <- readRDS(settings$sce)
    if (!methods::is(sce,"SingleCellExperiment")) stop("--sce must be a SingleCellExperiment RDS.")
    cells <- ids(colnames(sce),"cell")
    if (anyDuplicated(cells)) stop("Provide distinct cell names before exporting the embedding.")
    if (length(cells)<2L) stop("At least two cells are required to fit an embedding.")
    pca <- operation == "pca-original"
    name <- if (pca) "PCA" else "UMAP"
    call <- list(x=sce)
    if (!is.null(settings$dimred)) {
        if (!(settings$dimred %in% SingleCellExperiment::reducedDimNames(sce)))
            stop("Missing reduced dimension ",settings$dimred,". Run PCA first or choose an existing --dimred.")
        call$dimred <- settings$dimred
        if (!is.null(settings[["use-dims"]])) {
            n <- as.integer(settings[["use-dims"]])
            if (n > ncol(SingleCellExperiment::reducedDim(sce,call$dimred))) stop("--use-dims exceeds available dimensions.")
            call$n_dimred <- n
        }
    } else {
        assay <- opt("assay","logcounts")
        if (!(assay %in% SummarizedExperiment::assayNames(sce)))
            stop("Missing assay ",assay,". Supply normalized expression or select its name with --assay.")
        call$assay.type <- assay
        if (!is.null(settings$features)) {
            features <- readLines(settings$features,encoding="UTF-8",warn=FALSE)
            ids(features,"selected feature")
            if (!length(features)) stop("--features needs one or more feature names, one per line.")
            names <- ids(rownames(sce),"assay feature")
            if (any(!features %in% names)) stop("Unmatched feature IDs. Use literal row names from --sce.")
            if (anyDuplicated(names[names %in% features])) stop("Selected feature IDs are ambiguous in the SCE. Supply unique row names.")
            call$subset_row <- features
        }
        if (!is.null(settings$ntop)) call$ntop <- as.integer(settings$ntop)
        if (!is.null(settings$scale)) call$scale <- settings$scale == "true"
    }
    if (!is.null(settings$components)) call$ncomponents <- as.integer(settings$components)
    if (!is.null(settings$seed)) set.seed(as.integer(settings$seed))
    if (pca) {
        backend <- opt("backend","default")
        if (backend == "exact") call$BSPARAM <- BiocSingular::ExactParam()
        if (backend == "irlba") call$BSPARAM <- BiocSingular::IrlbaParam()
        result <- do.call(scater::runPCA,call)
    } else {
        if (!is.null(settings$threads)) call$n_threads <- as.integer(settings$threads)
        if (!is.null(settings$neighbors)) call$n_neighbors <- as.integer(settings$neighbors)
        if (!is.null(settings[["min-dist"]])) call$min_dist <- as.numeric(settings[["min-dist"]])
        result <- do.call(scater::runUMAP,call)
    }
    embedding <- SingleCellExperiment::reducedDim(result,name)
    prefix <- if (pca) "PC" else "UMAP"
    export_matrix(embedding,"cell",prefix,cells,"embedding.tsv")
    if (pca) {
        rotation <- attr(embedding,"rotation")
        export_matrix(rotation,"feature","PC",rownames(rotation),"loadings.tsv")
        v <- attr(embedding,"varExplained")
        pv <- attr(embedding,"percentVar")
        if (any(!is.finite(pv))) warning("Nonfinite percent variance from scater. Check for zero total feature variance.")
        write_tsv(data.frame(component=paste0("PC",seq_along(v)),variance_explained=v,percent_variance=pv),"variance.tsv")
    }
    saveRDS(result,file.path(out,"sce.rds"))
    versions <- vapply(packages,function(p) as.character(packageVersion(p)),character(1))
    write_tsv(data.frame(package=c("R",names(versions)),version=c(as.character(getRversion()),versions)),"runtime.tsv")
}
tryCatch(withCallingHandlers(main(),warning=function(w) {
    cat("WARNING. ",gsub("[\r\n]+"," ",conditionMessage(w)),"\n",sep="",file=stderr())
    invokeRestart("muffleWarning")
}),error=function(e) {cat(conditionMessage(e),"\n",file=stderr());quit(status=2L)})
