# Independent direct package calls for the generated finite-expression matrix controls.
args <- commandArgs(TRUE)
base <- args[1]
edition <- args[2]
stopifnot(as.character(utils::packageVersion("GSVA")) == edition)
cases <- read.delim(file.path(base, "cases.tsv"), stringsAsFactors=FALSE)
for (i in which(cases$edition == edition)) {
    case <- cases[i, ]
    here <- file.path(base, case$id)
    mat <- t(as.matrix(read.delim(file.path(here, "expression.tsv"), row.names=1,
                                 check.names=FALSE, quote="", comment.char="")))
    storage.mode(mat) <- case$storage
    sets <- strsplit(readLines(file.path(here, "sets.gmt")), "\t", fixed=TRUE)
    groups <- setNames(lapply(sets, function(g) tail(g, -2)), vapply(sets, "[[", "", 1L))
    if (case$type == "summarized-experiment") {
        mat <- SummarizedExperiment::SummarizedExperiment(assays=list(counts=mat))
    }
    tryCatch({
        if (edition == "1.40.1") {
            ans <- GSVA::gsva(mat, groups, kcdf=case$kernel, min.sz=case$min, max.sz=case$max,
                              verbose=FALSE, BPPARAM=BiocParallel::SerialParam())
        } else {
            p <- GSVA::gsvaParam(mat, groups, minSize=case$min, maxSize=case$max, kcdf=case$kernel)
            ans <- GSVA::gsva(p, verbose=FALSE, BPPARAM=BiocParallel::SerialParam())
        }
        if (inherits(ans, "SummarizedExperiment")) ans <- SummarizedExperiment::assay(ans, "es")
        ans <- as.matrix(ans)
        rows <- c(paste(c("sample_id", rownames(ans)), collapse="\t"),
                  vapply(seq_len(ncol(ans)), function(j) paste(c(colnames(ans)[j],
                         sprintf("%.17g", ans[,j])), collapse="\t"), ""))
        writeLines(rows, file.path(here, "original.tsv"))
    }, error=function(e) writeLines(conditionMessage(e), file.path(here, "original-error.txt")))
}
