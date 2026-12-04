# Calls the installed, explicitly selected GSVA release on the supplied expression values.
args <- commandArgs(TRUE)
stopifnot(length(args) == 10L)
input <- args[1]; gmt <- args[2]; out <- args[3]; edition <- args[4]
kernel <- args[5]; input_class <- args[6]; min_size <- as.numeric(args[7])
max_size <- as.numeric(args[8]); storage <- args[9]; library_dir <- args[10]
if (nzchar(library_dir)) .libPaths(c(library_dir, .libPaths()))
warnings_seen <- character()
fail <- function(code, detail) {
    writeLines(detail, file.path(out, "diagnostic.txt"))
    quit(save="no", status=code)
}
packages <- c("GSVA", "SummarizedExperiment", "BiocParallel", "jsonlite")
for (package in packages) {
    if (!requireNamespace(package, quietly=TRUE))
        fail(3L, paste("Unable to load R package", package, "from this R environment."))
}
found <- as.character(utils::packageVersion("GSVA"))
if (!identical(found, edition))
    fail(3L, sprintf("GSVA %s is loaded; this run requires GSVA %s.", found, edition))

read_input <- function() {
    con <- if (endsWith(input, ".gz")) gzfile(input, "rt") else file(input, "rt")
    on.exit(close(con))
    tab <- utils::read.delim(con, check.names=FALSE, colClasses="character", na.strings=character(),
                             quote="", comment.char="", strip.white=FALSE)
    if (ncol(tab) < 2L || nrow(tab) == 0L || names(tab)[1] != "sample_id" ||
        any(!nzchar(names(tab)[-1])) || any(!nzchar(tab[[1]])))
        stop("Provide a sample_id column, nonempty gene identifiers and at least one sample.")
    tokens <- as.matrix(tab[-1])
    measured <- suppressWarnings(as.numeric(tokens))
    if (any(!is.finite(measured)))
        stop("This bulk-expression interface requires finite numeric values. Supply the study's prepared expression matrix.")
    if (storage == "integer") {
        if (any(measured != trunc(measured)) || any(abs(measured) > .Machine$integer.max))
            stop("Integer storage requires integral values within R's integer range; use double storage for normalized expression.")
        measured <- as.integer(measured)
    }
    t(matrix(measured, nrow=nrow(tab), dimnames=list(tab[[1]], names(tab)[-1])))
}

read_groups <- function() {
    lines <- readLines(gmt, warn=FALSE)
    fields <- strsplit(lines, "\t", fixed=TRUE)
    if (length(fields) == 0L || any(lengths(fields) < 3L) ||
        any(vapply(fields, function(x) !nzchar(x[1]) || any(!nzchar(x[-(1:2)])), logical(1))))
        stop("Each GMT row needs a nonempty set name, a description and one or more gene identifiers.")
    groups <- lapply(fields, function(x) x[-(1:2)])
    names(groups) <- vapply(fields, "[[", "", 1L)
    if (anyDuplicated(names(groups))) stop("GMT set names must be unique.")
    groups
}

run <- function() {
    expr <- read_input()
    groups <- read_groups()
    argument <- if (input_class == "matrix") expr else
        SummarizedExperiment::SummarizedExperiment(assays=list(counts=expr))
    if (kernel == "Poisson" && any(expr < 0))
        warning("The submitted Poisson assay includes negative values. Verify the original preparation before interpreting scores.")
    if (edition == "1.40.1") {
        result <- GSVA::gsva(argument, groups, method="gsva", kcdf=kernel, min.sz=min_size, max.sz=max_size,
                             verbose=TRUE, BPPARAM=BiocParallel::SerialParam(progressbar=FALSE))
    } else {
        parameter <- GSVA::gsvaParam(argument, groups, minSize=min_size, maxSize=max_size, kcdf=kernel)
        result <- GSVA::gsva(parameter, verbose=TRUE, BPPARAM=BiocParallel::SerialParam(progressbar=FALSE))
    }
    scores <- if (inherits(result, "SummarizedExperiment")) SummarizedExperiment::assay(result, "es") else result
    scores <- as.matrix(scores)
    if (nrow(scores) < 1L || !identical(colnames(scores), colnames(expr)) ||
        is.null(rownames(scores)) || anyDuplicated(rownames(scores)) || any(!rownames(scores) %in% names(groups)))
        stop("Original GSVA output has missing or unexpected score axes. Inspect the GSVA log.")
    if (any(!is.finite(scores)))
        warning(sprintf("Original GSVA returned %d nonfinite scores. Inspect scores.tsv and the study input.",sum(!is.finite(scores))))
    file_scores <- file(file.path(out, "scores.tsv"), "wt")
    tryCatch({
        writeLines(paste(c("sample_id", rownames(scores)), collapse="\t"), file_scores)
        for (i in seq_len(ncol(scores)))
            writeLines(paste(c(colnames(scores)[i], sprintf("%.17g", scores[,i])), collapse="\t"), file_scores)
    }, finally=close(file_scores))
    unique_sizes <- lengths(lapply(groups, unique))
    missing <- lapply(groups, setdiff, y=rownames(expr))
    absent <- lengths(missing)
    emitted <- names(groups) %in% rownames(scores)
    coverage <- data.frame(signature=names(groups), listed_members=lengths(groups), unique_members=unique_sizes,
                           present_before_upstream_filtering=unique_sizes-absent, absent_from_input=absent,
                           status=ifelse(emitted, "scored", "omitted_by_GSVA"))
    utils::write.table(coverage, file.path(out, "coverage.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
    absent_ids <- data.frame(signature=rep(names(groups), absent), absent_gene_id=as.character(unlist(missing, use.names=FALSE)))
    utils::write.table(absent_ids, file.path(out, "unmatched.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
    if (any(absent)) warning(sprintf("%d distinct set/gene pairs are absent from the expression matrix; see unmatched.tsv.",sum(absent)))
    if (any(!emitted)) warning(sprintf("GSVA omitted %d gene sets after filtering and size limits; see coverage.tsv.",sum(!emitted)))
    if (any(lengths(groups) != unique_sizes))
        warning("Repeated GMT gene members were forwarded to the original GSVA release; consult coverage.tsv.")
    manifest <- list(edition=edition, api=if (edition=="1.40.1") "gsva(expr, groups)" else "gsva(gsvaParam(expr, groups))",
                     kernel=kernel, input_class=input_class, assay=if (input_class=="matrix") NULL else "counts",
                     storage_mode=storage.mode(expr), method="gsva", min_size=min_size,
                     max_size=if (is.infinite(max_size)) "Inf" else max_size, features=nrow(expr), samples=ncol(expr),
                     input_gene_sets=length(groups), scored_gene_sets=nrow(scores), R=R.version.string,
                     packages=as.list(vapply(packages,function(p) as.character(utils::packageVersion(p)),"")),
                     parallel="SerialParam", upstream_warnings=as.list(warnings_seen))
    jsonlite::write_json(manifest, file.path(out, "runtime.json"), auto_unbox=TRUE, pretty=TRUE, null="null")
    if (length(warnings_seen)) writeLines(warnings_seen, file.path(out, "warnings.txt"))
}

tryCatch(withCallingHandlers(run(), warning=function(w) {
    warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
    message("GSVA warning: ", conditionMessage(w))
    invokeRestart("muffleWarning")
}), error=function(e) fail(2L, conditionMessage(e)))
