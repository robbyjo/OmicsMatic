# SPDX-License-Identifier: GPL-3.0-or-later
# Runs original Bioconductor methods. The P201 profile follows the published IST_DEX model.
args <- commandArgs(trailingOnly = TRUE)
opt <- setNames(as.list(args[seq(2, length(args), by = 2)]), args[seq(1, length(args), by = 2)])
getopt <- function(name, default = NULL) if (is.null(opt[[name]])) default else opt[[name]]
flag <- function(name, default) identical(getopt(name, if (default) "true" else "false"), "true")
note <- function(msg) cat(gsub("[\r\n]+", " ", msg), "\n", file = "upstream-warnings.txt", append = TRUE, sep = "")
skip <- function(msg) {writeLines(msg, "source-error.txt"); quit(status = 3, save = "no")}
need <- function(pkg) if (!requireNamespace(pkg, quietly = TRUE)) skip(paste("Cannot load", pkg, "from the selected R libraries"))
emit <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
table_in <- function(path) {
    d <- read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE,
                    colClasses = "character", na.strings = character(), fill = FALSE, row.names = NULL)
    if (!nrow(d) || any(!nzchar(names(d))) || anyDuplicated(names(d))) stop("Empty or duplicate columns in ", path)
    d
}
matrix_in <- function(path, samples, fractions = FALSE) {
    d <- table_in(path)
    if (!identical(head(names(d), 2), c("gene_id", "feature_id")) || !setequal(names(d)[-(1:2)], samples))
        stop("Expected gene_id, feature_id and exactly the sample metadata IDs in ", path)
    ids <- d[,1:2,drop = FALSE]
    if (any(!nzchar(ids$gene_id)) || any(!nzchar(ids$feature_id)) || anyDuplicated(ids))
        stop("Empty or duplicate gene_id / feature_id pair in ", path)
    raw <- as.matrix(d[,samples,drop = FALSE])
    x <- suppressWarnings(matrix(as.numeric(raw), nrow = nrow(raw), dimnames = dimnames(raw)))
    if (any(!is.finite(x) & !(fractions & (raw %in% c("NA", "NaN", "")))) ||
        any(x < 0, na.rm = TRUE) || (fractions && any(x > 1, na.rm = TRUE)))
        stop("Invalid numeric values in ", path)
    list(ids = ids, key = paste(ids$gene_id, ids$feature_id, sep = "\t"), x = x)
}
aligned <- function(name, counts, samples) {
    m <- matrix_in(opt[[name]], samples, name == "fractions")
    if (!setequal(m$key, counts$key)) stop("--", name, " has different feature keys from --counts")
    m$x[match(counts$key, m$key),,drop = FALSE]
}
coerce_design <- function(meta, covariates, p201) {
    for (k in covariates) {
        x <- meta[[k]]
        if (any(!nzchar(x) | x == "NA")) stop("Missing values in covariate ", k)
        x <- type.convert(x, as.is = TRUE, na.strings = character())
        if (is.numeric(x) && any(!is.finite(x))) stop("Nonfinite covariate ", k)
        if (!is.numeric(x) || (p201 && length(unique(x))*2 <= length(x))) x <- factor(x)
        meta[[k]] <- x
    }
    meta
}

analyze <- function() {
    options(digits = 17)
    need("DEXSeq")
    version <- as.character(packageVersion("DEXSeq"))
    if (!is.null(opt$release) && opt$release != version)
        skip(paste("Requested DEXSeq", opt$release, "but selected R library supplies", version))
    suppressPackageStartupMessages(library(DEXSeq))
    writeLines(c(paste("DEXSeq", version), paste("DESeq2", packageVersion("DESeq2")), R.version.string),
               "runtime-versions.txt")
    p201 <- identical(getopt("profile", "standard"), "p201")
    ref <- opt$reference
    test <- opt$test
    meta <- table_in(opt$samples)
    if (!all(c("sample_id", "condition") %in% names(meta)) || anyDuplicated(meta$sample_id) ||
        any(!nzchar(meta$sample_id)) || any(!nzchar(meta$condition))) stop("Invalid sample_id / condition metadata")
    ids <- meta$sample_id
    rownames(meta) <- ids
    if (!all(c(ref,test) %in% meta$condition)) stop("Reference or test condition is absent from sample metadata")
    covariates <- if (!is.null(opt$covariates)) trimws(strsplit(opt$covariates, ",", fixed = TRUE)[[1]]) else character()
    if (any(!covariates %in% names(meta)) || any(make.names(covariates) != covariates) || anyDuplicated(covariates) ||
        any(covariates %in% c("sample_id","condition","sample","exon")))
        stop("Covariates must be distinct, existing syntactic metadata names other than the sample/condition fields")
    counts <- matrix_in(opt$counts, ids)
    mapped <- data.frame(groupID = gsub("[ :]", "", counts$ids$gene_id),
                         featureID = gsub("[ :]", "", counts$ids$feature_id))
    if (anyDuplicated(mapped) || any(!nzchar(mapped$groupID)) || any(!nzchar(mapped$featureID)))
        stop("DEXSeq identifier sanitization would create a duplicate or empty feature key")
    emit(cbind(counts$ids, mapped), "id-map.tsv")
    sel <- meta$condition %in% c(ref,test)
    selected <- meta[sel,c("condition",covariates),drop = FALSE]
    selected$condition <- factor(selected$condition, levels = c(ref,test))
    if (min(table(selected$condition)) < 2) note("A condition has a single sample. Interpret biological variability and inferred differential usage cautiously.")
    nuisance <- covariates[vapply(selected[,covariates,drop = FALSE], function(x) length(unique(x)) > 1, logical(1))]
    if (length(nuisance) < length(covariates)) note(paste("Constant pairwise covariates omitted:", paste(setdiff(covariates,nuisance),collapse = ", ")))
    selected <- coerce_design(selected[,c("condition",nuisance),drop = FALSE], nuisance, p201)
    base_design <- if (length(nuisance)) model.matrix(reformulate(nuisance),selected) else matrix(1,nrow(selected),1)
    if (qr(cbind(base_design, as.integer(selected$condition)))$rank == qr(base_design)$rank)
        stop("The reference/test contrast is fully confounded with selected covariates")
    base_terms <- c("sample","exon", if (length(nuisance)) paste0("exon:",nuisance))
    reduced <- reformulate(base_terms)
    full <- reformulate(c(base_terms,"condition:exon"))
    integer_counts <- function(x) {
        if (any(x > .Machine$integer.max) || (!p201 && any(x != round(x))))
            stop("Standard counts must be nonnegative integers; use --profile p201 for rounded transcript counts. Values must fit an R integer.")
        round(x)
    }
    x <- integer_counts(counts$x[,sel,drop = FALSE])
    alt <- if (!is.null(opt[["alternative-counts"]])) integer_counts(aligned("alternative-counts",counts,ids)[,sel,drop = FALSE]) else NULL
    d <- DEXSeqDataSet(countData = x, alternativeCountData = alt, sampleData = selected, design = full,
                       featureID = counts$ids$feature_id, groupID = counts$ids$gene_id)
    if (!is.null(opt[["exon-reference"]])) {
        first <- opt[["exon-reference"]]
        order <- c(first,setdiff(c("this","others"),first))
        stopifnot(length(order)==2L)
        SummarizedExperiment::colData(d)$exon <- factor(as.character(SummarizedExperiment::colData(d)$exon),levels=order)
    }
    param <- BiocParallel::SerialParam()
    fit_type <- getopt("fit-type", "parametric")
    filter <- flag("independent-filtering", !p201)
    fold <- flag("fold-changes", !p201)
    d <- DEXSeq::estimateSizeFactors(d)
    d <- DEXSeq::estimateDispersions(d, fitType = fit_type, quiet = TRUE, BPPARAM = param)
    d <- testForDEU(d, fullModel = full, reducedModel = reduced, BPPARAM = param)
    if (fold) d <- estimateExonFoldChanges(d, fitExpToVar = "condition", denominator = ref, BPPARAM = param)
    result <- DEXSeqResults(d, independentFiltering = filter)
    dir.create("original")
    saveRDS(d, "original/fit.rds")
    saveRDS(result, "original/results.rds")
    scalar <- setdiff(names(result), c("genomicData","countData","transcripts"))
    fields <- as.data.frame(result[,scalar,drop = FALSE])
    emit(fields, "results.tsv")
    sf <- DESeq2::sizeFactors(d)[seq_len(nrow(selected))]
    if (any(!is.finite(sf) | sf <= 0)) stop("Invalid size factors returned by original DEXSeq")
    emit(data.frame(sample_id = rownames(selected), size_factor = sf), "size-factors.tsv")
    q <- tryCatch(DEXSeq::perGeneQValue(result),error = function(e) {
        note(paste("Original perGeneQValue unavailable:",conditionMessage(e),". Inspect feature-level results and tested genes."));numeric()
    })
    emit(data.frame(groupID = as.character(names(q)), qvalue = as.numeric(q)), "per-gene.tsv")
    if (anyNA(result$pvalue) || anyNA(result$padj)) note(sprintf("Original DEXSeq returned %d unavailable p-values and %d unavailable adjusted p-values among %d features. Review zero counts, dispersion fitting and independent filtering.",sum(is.na(result$pvalue)),sum(is.na(result$padj)),nrow(result)))
    fit_used <- attr(DESeq2::dispersionFunction(d),"fitType")
    if (!is.null(fit_used) && fit_used != fit_type) note(paste("Original dispersion fitting used", fit_used, "after requesting", fit_type, ". See runtime.log."))
    writeLines(c(paste("full",deparse1(full)),paste("reduced",deparse1(reduced)),paste("reference",ref),
                 paste("test",test),paste("fitType",fit_type),paste("independentFiltering",filter),
                 paste("foldChanges",fold),paste("exonLevels",paste(levels(SummarizedExperiment::colData(d)$exon),collapse=",")),
                 paste("selected_samples",nrow(selected))),"model.txt")
    if (!is.null(opt$fractions) || !is.null(opt$abundance)) usage(counts, meta, covariates, mapped, fields, p201)
}
usage <- function(counts, meta, covariates, mapped, fields, p201) {
    supplied <- !is.null(opt$fractions)
    kind <- if (supplied) "fractions" else "abundance"
    x <- aligned(kind, counts, meta$sample_id)
    correct <- !supplied && flag("correct-abundance", p201 && length(covariates)>0)
    if (correct) {
        need("limma")
        need("MASS")
        nuisance <- covariates[vapply(meta[,covariates,drop = FALSE],function(x) length(unique(x))>1,logical(1))]
        if (!length(nuisance)) stop("Abundance correction needs a varying --covariates column")
        md <- coerce_design(meta,nuisance,TRUE)
        md$condition <- factor(md$condition, levels=unique(md$condition))
        design <- model.matrix(reformulate(c("condition",nuisance), intercept=FALSE),md)
        keep <- seq_len(nlevels(md$condition))
        if (qr(design)$rank<ncol(design)) stop("Abundance correction design is rank deficient")
        corr <- limma::removeBatchEffect(log2(x+1), design=design[,keep,drop=FALSE],
                                          covariates=design[,-keep,drop=FALSE],method="robust")
        x <- pmax(2^corr-1,0)
    }
    if (!supplied) {
        total <- rowsum(x, counts$ids$gene_id, reorder=FALSE)
        x <- round(round(x / total[match(counts$ids$gene_id,rownames(total)),,drop=FALSE],4),3)
    }
    if (anyNA(x)) note(paste(sum(is.na(x)), "undefined sample fractions omitted from condition means. Inspect per-sample fractions and group sizes."))
    emit(cbind(counts$ids, as.data.frame(x,check.names=FALSE)), "fractions.tsv")
    a <- x[,meta$condition==opt$reference,drop=FALSE]
    b <- x[,meta$condition==opt$test,drop=FALSE]
    v <- data.frame(counts$ids,condition_1=opt$reference,condition_2=opt$test,
                    IF_overall=rowMeans(x,na.rm=TRUE),IF1=rowMeans(a,na.rm=TRUE),IF2=rowMeans(b,na.rm=TRUE))
    v$dIF <- v$IF2-v$IF1
    v$n_reference <- rowSums(!is.na(a))
    v$n_test <- rowSums(!is.na(b))
    ix <- match(paste(mapped$groupID,mapped$featureID,sep="\t"),paste(fields$groupID,fields$featureID,sep="\t"))
    stopifnot(!anyNA(ix))
    v$isoform_switch_q_value <- fields$padj[ix]
    v$gene_switch_q_value <- ave(v$isoform_switch_q_value, fields$groupID[ix], FUN=function(z) min(c(1,z),na.rm=TRUE))
    v$significant_switch <- v$isoform_switch_q_value<0.05 & abs(v$dIF)>0.1
    emit(v,"usage.tsv")
    cat(paste("fraction_source",kind,"robust_abundance_correction",correct),"\n", file="model.txt",append=TRUE)
}
tryCatch(withCallingHandlers(analyze(),warning=function(w) {
    note(paste("Original R warning:",conditionMessage(w)))
    invokeRestart("muffleWarning")
}),error=function(e) {
    writeLines(conditionMessage(e),"source-error.txt")
    message("DEXSeq failed: ",conditionMessage(e))
    quit(status=2,save="no")
})
